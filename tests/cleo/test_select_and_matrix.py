"""Module 05 cleo_select_features + cleo_build_feature_matrix on synthetic data: (score cut, E412),
 (forced genes FIRST, budget), E411, E413, the distal filter, the budget stop, and the matrix (log1p X, by NAME,
selection order, float64, E501). The Skin 245 reproduction is tests/reproduction/module05/run_skin_selection.sh."""
import os

import numpy as np
import pandas as pd
import pytest

from cleo_helpers import read_parquet, run_r_rule, selection_inputs, sel_params, write_tss


def run_sel(tmp, f, params, tag="sel"):
    out = {k: os.path.join(tmp, tag, v) for k, v in dict(features="selected_features.tsv", pairs="enhancer_gene_pairs.tsv",
                                                          candidates="candidate_pairs.tsv.gz").items()}
    rc, log = run_r_rule("select_features.R", os.path.join(tmp, tag, "run"), "cleo_select_features", f, out, params)
    feats = pd.read_csv(out["features"], sep="\t") if rc == 0 else None
    return rc, log, feats, out


def test_basic_tf_first_and_budget(tmp_path):
    f, md5, g, p = selection_inputs(str(tmp_path / "in"))
    rc, log, F, out = run_sel(str(tmp_path), f, sel_params(md5=md5, max_features=3 + 6 + 12))
    assert rc == 0, log
    assert list(F.feature[:3]) == ["TF1", "TF2", "TF3"] and (F.type[:3] == "TF").all()
    # all_first: the 3 TFs are targets first (2 enhancers each = 6), then G01..G03 (1 + 2 features each) until 21
    tg = F[F.is_target]
    assert list(tg.feature[:3]) == ["TF1", "TF2", "TF3"]
    assert len(F) <= 21 and "budget max_features 21 reached" in log, log
    assert list(F.feature) == list(F.sort_values("order").feature)
    assert (F[F.type == "Enhancer"].start0 >= 0).all()
    pr = pd.read_csv(out["pairs"], sep="\t")
    assert set(pr.peak) == set(F[F.type == "Enhancer"].feature)
    assert "candidate pairs with enhancer score >= min_enhancer_score 0" in log and "enhancer scores (combined" in log


def test_fs1_score_cut_and_E412(tmp_path):
    f, md5, g, p = selection_inputs(str(tmp_path / "in"), peak_score=0.6)
    rc, log, F, _ = run_sel(str(tmp_path), f, sel_params(md5=md5, min_enhancer_score=0.8))
    assert rc != 0 and "[CLEO-E412]" in log and "0 candidate enhancer-gene pairs" in log, log
    rc, log, F, _ = run_sel(str(tmp_path), f, sel_params(md5=md5, min_enhancer_score=0.595), tag="cut2")
    assert rc == 0, log
    # the second enhancer of each gene scores 0.59 < 0.595: one enhancer per target
    assert (F[F.is_target].n_enhancers == 1).all()


def test_fs2_forced_gene_first_and_counted(tmp_path):
    # INS-like: last in the ranking, 1 candidate enhancer, not a TF. Budget so tight that Skin's loop stops before it.
    f, md5, g, p = selection_inputs(str(tmp_path / "in"), extra_genes=("INS",), peaks_per_gene=1)
    g.loc[g.feature == "INS", ["combined", "mean_pct", "pct_S1", "pct_S2"]] = 0.0046
    g.to_csv(f["genes"], sep="\t", index=False)
    params = sel_params(md5=md5, max_features=3 + 3 + 4, force_include=["INS"])
    rc, log, F, out = run_sel(str(tmp_path), f, params)
    assert rc == 0, log
    assert "INS" in set(F.feature) and bool(F.set_index("feature").loc["INS", "forced"])
    hv = list(F[F.is_target & (F.type == "HVG")].feature)
    assert hv[0] == "INS", hv                                   # admitted FIRST (the log shows it came before the TF targets)
    assert log.index("forced gene INS admitted first") < log.index("COUNT  targets:")
    assert len(F) <= 10                                         # counts toward the budget
    pr = pd.read_csv(out["pairs"], sep="\t")
    assert (pr.gene == "INS").sum() == 1
    assert "forced gene INS admitted first as a target with 1 enhancer(s)" in log
    # without force_include INS is never reached (Skin's behaviour)
    rc, log, F2, _ = run_sel(str(tmp_path), f, sel_params(md5=md5, max_features=10), tag="noforce")
    assert rc == 0 and "INS" not in set(F2.feature)
    # forced genes count toward n_targets as well
    rc, log, F3, _ = run_sel(str(tmp_path), f, sel_params(md5=md5, force_include=["INS"], n_targets=1), tag="ntarg")
    assert rc == 0, log
    assert list(F3[F3.is_target & (F3.type == "HVG")].feature) == ["INS"]


def test_fs2_forced_without_enhancer_and_over_budget(tmp_path):
    f, md5, g, p = selection_inputs(str(tmp_path / "in"), extra_genes=("LONELY",), peaks_per_gene=2)
    # LONELY's peaks: remove them (its TSS has no distal peak within the window)
    p = p[~p.feature.isin(p.feature.iloc[-2:])]
    p.to_csv(f["peaks"], sep="\t", index=False)
    rc, log, F, _ = run_sel(str(tmp_path), f, sel_params(md5=md5, force_include=["LONELY"]))
    assert rc == 0, log
    row = F.set_index("feature").loc["LONELY"]
    assert row.type == "HVG" and bool(row.forced) and not bool(row.is_target)
    assert "NOTE   forced gene LONELY has no candidate enhancer" in log
    # forced genes ALONE over the budget -> E412
    rc, log, _, _ = run_sel(str(tmp_path), f, sel_params(md5=md5, force_include=["G05", "G06"], max_features=3 + 2 + 3), tag="over")
    assert rc != 0 and "[CLEO-E412]" in log and "forced genes alone exceed the budget" in log, log
    # a forced gene missing from module 03's list -> E403
    rc, log, _, _ = run_sel(str(tmp_path), f, sel_params(md5=md5, force_include=["NOT_THERE"]), tag="miss")
    assert rc != 0 and "[CLEO-E403]" in log


def test_E411_not_detected_in_a_sample(tmp_path):
    # rank_method mean case: G01 has percentile 0 in S2 but a positive combined score
    f, md5, g, p = selection_inputs(str(tmp_path / "in"), gene_pct={("G01", "S2"): 0.0})
    rc, log, _, _ = run_sel(str(tmp_path), f, sel_params(md5=md5))
    assert rc != 0 and "[CLEO-E411]" in log and "G01 in S2" in log, log


def test_E413_tss_table(tmp_path):
    f, md5, g, p = selection_inputs(str(tmp_path / "in"))
    rc, log, _, _ = run_sel(str(tmp_path), f, sel_params(md5="0" * 32), tag="md5")
    assert rc != 0 and "[CLEO-E413]" in log and "content md5" in log
    f2 = dict(f, tss=str(tmp_path / "missing.tsv.gz"))
    rc, log, _, _ = run_sel(str(tmp_path), f2, sel_params(md5=md5), tag="missing")
    assert rc != 0 and "[CLEO-E413]" in log
    bad = str(tmp_path / "cut.tsv.gz")
    open(bad, "wb").write(open(f["tss"], "rb").read()[:40])          # an interrupted copy
    rc, log, _, _ = run_sel(str(tmp_path), dict(f, tss=bad), sel_params(md5=md5), tag="cut")
    assert rc != 0 and "[CLEO-E413]" in log


def test_distal_filter_uses_every_tss(tmp_path):
    # an unnamed TSS (gene NA) 1 kb from G01's first enhancer removes that enhancer; with min_tss_dist_bp 0 it stays
    f, md5, g, p = selection_inputs(str(tmp_path / "in"))
    first = p[p.feature.str.startswith("chr1_")].iloc[6]           # G01's first peak (after the 3 TFs x 2 peaks)
    rows = [("chr1", 1_000_000 * (i + 1), "+", str(1000 + i), n) for i, n in enumerate(g.feature)]
    rows.append(("chr1", int(first.start0) + 250 + 1000, "-", "999999", "NA"))
    md5 = write_tss(f["tss"], rows)
    rc, log, F, _ = run_sel(str(tmp_path), f, sel_params(md5=md5))
    assert rc == 0 and first.feature not in set(F.feature), log
    rc, log, F0, _ = run_sel(str(tmp_path), f, sel_params(md5=md5, min_tss_dist_bp=0), tag="off")
    assert rc == 0 and first.feature in set(F0.feature)


def test_L1_pair_at_window_plus_1_bp_excluded(tmp_path):
    # findOverlaps(maxgap = window) also accepts a midpoint-TSS distance of window + 1 (gap =
    # distance - 1 for width-1 ranges). Such a pair must not become a candidate (it used to be selected and then
    # stop the run with E901 dist_window). G05's TSS is at 8 Mb; peaks of 500 bp have their midpoint at start0 + 250.
    w, t = 50_000, 8_000_000
    extra = [(f"chr1_{s0 + 1}_{s0 + 500}", "chr1", s0, s0 + 500, 0.95) for s0 in (t + w - 250, t + w + 1 - 250)]
    f, md5, g, p = selection_inputs(str(tmp_path / "in"), extra_peaks=extra)
    rc, log, F, out = run_sel(str(tmp_path), f, sel_params(md5=md5, window_bp=w))
    assert rc == 0, log
    cand = pd.read_csv(out["candidates"], sep="\t")
    g5 = cand[cand.gene == "G05"].set_index("peak").dist
    assert g5[extra[0][0]] == w and extra[1][0] not in g5.index and (cand.dist <= w).all()
    assert extra[0][0] in set(F.feature) and extra[1][0] not in set(F.feature)
    assert "NOTE   1 enhancer-gene pair(s) at window + 1 bp removed" in log


def test_tf_target_mode_none_and_exclude(tmp_path):
    f, md5, g, p = selection_inputs(str(tmp_path / "in"))
    rc, log, F, _ = run_sel(str(tmp_path), f, sel_params(md5=md5, tf_target_mode="none", exclude_targets=["G01"]))
    assert rc == 0, log
    t = set(F[F.is_target].feature)
    assert not t & {"TF1", "TF2", "TF3", "G01"} and {"TF1", "TF2", "TF3"} <= set(F.feature)


# ---- the matrix -------------------------------------------------------------------------------------------------------
def write_h5mu(path, rna, genes, atac, peaks, mcs, atac_mcs=None):
    import anndata as ad
    import mudata as md
    import scipy.sparse as sp

    mods = {}
    for name, cnt, feats, obs in (("rna", rna, genes, mcs), ("atac", atac, peaks, atac_mcs or mcs)):
        m = sp.csr_matrix(np.asarray(cnt, dtype=np.float64))
        tot = np.asarray(m.sum(axis=1)).ravel(); tot[tot == 0] = 1
        x = sp.csr_matrix(sp.diags(1e4 / tot) @ m).log1p().astype(np.float32)
        a = ad.AnnData(X=x, obs=pd.DataFrame(index=list(obs)), var=pd.DataFrame(index=list(feats)))
        a.layers["counts"] = m
        mods[name] = a
    md.MuData(mods).write(path)


def matrix_case(tmp, constant=None):
    rng = np.random.default_rng(42)
    genes = ["GB", "GA", "TF_X", "G-dash"]; peaks = ["chr1_101_600", "chr1_1001_1500", "chr2_5_505"]
    mcs = [f"SEACell-{i}" for i in range(30)]
    rna = rng.poisson(5, (30, 4)).astype(float); atac = rng.poisson(3, (30, 3)).astype(float)
    if constant:
        atac[:, peaks.index(constant)] = 0
    h = os.path.join(tmp, "S1.variable.h5mu"); write_h5mu(h, rna, genes, atac, peaks, mcs)
    sel = pd.DataFrame({"feature": ["TF_X", "chr2_5_505", "GA", "chr1_101_600", "G-dash"],
                        "type": ["TF", "Enhancer", "HVG", "Enhancer", "HVG"]})
    sf = os.path.join(tmp, "selected_features.tsv"); sel.to_csv(sf, sep="\t", index=False)
    return h, sf, sel, rna, atac, genes, peaks


def run_mat(tmp, h, sf, tag="m"):
    out = os.path.join(tmp, tag, "S1.feature_matrix.parquet")
    rc, log = run_r_rule("build_feature_matrix.R", os.path.join(tmp, tag, "run"), "cleo_build_feature_matrix",
                         dict(mc=h, features=sf), [out], dict(seed=42), wildcards=dict(sample="S1"))
    return rc, log, out


def test_matrix_by_name_order_values(tmp_path):
    h, sf, sel, rna, atac, genes, peaks = matrix_case(str(tmp_path))
    rc, log, out = run_mat(str(tmp_path), h, sf)
    assert rc == 0, log
    m = read_parquet(out)
    assert list(m.columns) == ["metacell"] + list(sel.feature)            # selection order, matched by NAME
    assert all(m[c].dtype == np.float64 for c in sel.feature)
    # expected: log1p CP10k over ALL features of the modality (as X), float32 storage, then scale() (sd n - 1)
    def x(cnt):
        tot = cnt.sum(axis=1, keepdims=True); return np.log1p((cnt * 1e4 / tot)).astype(np.float32).astype(np.float64)
    full = pd.concat([pd.DataFrame(x(rna), columns=genes), pd.DataFrame(x(atac), columns=peaks)], axis=1)[list(sel.feature)]
    z = (full - full.mean()) / full.std(ddof=1)
    assert np.max(np.abs(m[list(sel.feature)].values - z.values)) < 1e-12
    assert "n / p" in log and "detection (fraction of metacells > 0)" in log


def test_matrix_E501_constant_missing_obs(tmp_path):
    h, sf, *_ = matrix_case(str(tmp_path), constant="chr1_101_600")
    rc, log, _ = run_mat(str(tmp_path), h, sf)
    assert rc != 0 and "[CLEO-E501]" in log and "constant in 1 features (chr1_101_600)" in log, log
    (tmp_path / "b").mkdir()
    h, sf, sel, *_ = matrix_case(str(tmp_path / "b"))
    pd.concat([sel, pd.DataFrame({"feature": ["NOT_HERE"], "type": ["HVG"]})]).to_csv(sf, sep="\t", index=False)
    rc, log, _ = run_mat(str(tmp_path / "b"), h, sf)
    assert rc != 0 and "[CLEO-E501]" in log and "NOT_HERE" in log
    # RNA and ATAC metacells differ -> E501
    d = tmp_path / "c"; d.mkdir()
    rng = np.random.default_rng(1)
    write_h5mu(str(d / "S1.variable.h5mu"), rng.poisson(5, (5, 2)), ["A", "B"], rng.poisson(5, (5, 1)), ["chr1_1_500"],
               [f"m{i}" for i in range(5)], atac_mcs=[f"m{i}" for i in (1, 0, 2, 3, 4)])
    pd.DataFrame({"feature": ["A", "chr1_1_500"], "type": ["HVG", "Enhancer"]}).to_csv(d / "sf.tsv", sep="\t", index=False)
    rc, log, _ = run_mat(str(d), str(d / "S1.variable.h5mu"), str(d / "sf.tsv"))
    assert rc != 0 and "[CLEO-E501]" in log and "RNA and ATAC metacells differ" in log


def test_identity_tf_is_a_tf_feature_like_the_others(tmp_path):
    """Identity TFs: module 03 appends them (identity_tf TRUE, lowest scores), module 04 lists them in
    tfs.tsv; module 05 treats them as TFs: always features, inside the budget; forced non-TF genes still come first."""
    f, md5, g, p = selection_inputs(str(tmp_path / "in"), extra_genes=("INS", "PDX1"), peaks_per_gene=1)
    g.loc[g.feature.isin(["INS", "PDX1"]), ["combined", "mean_pct", "pct_S1", "pct_S2"]] = 0.01
    g["identity_tf"] = g.feature == "PDX1"
    g.to_csv(f["genes"], sep="\t", index=False)
    pd.DataFrame({"feature": ["TF1", "TF2", "TF3", "PDX1"], "identity_tf": [False, False, False, True]}).to_csv(f["tfs"], sep="\t", index=False)
    rc, log, F, out = run_sel(str(tmp_path), f, sel_params(md5=md5, max_features=4 + 2 + 4, force_include=["INS"]))
    assert rc == 0, log
    Fi = F.set_index("feature")
    assert list(F.feature[:4]) == ["TF1", "TF2", "TF3", "PDX1"] and (F.type[:4] == "TF").all()   # always a feature, as a TF
    assert Fi.loc["INS", "forced"] and list(F[F.is_target & (F.type == "HVG")].feature)[0] == "INS"   # forced first, as before
    assert len(F) <= 10
    assert "identity TFs among the TFs (module 03 features.identity_tfs; always features like every TF): 1 = PDX1" in log
    # all_first: PDX1 (a TF with a candidate enhancer) is a TF target before the non-TF genes
    assert Fi.loc["PDX1", "is_target"]
