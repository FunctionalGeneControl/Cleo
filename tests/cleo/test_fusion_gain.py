"""Per-donor held-out fusion gain (fit_fusion.R output cv_per_sample, final-boot) on synthetic data.

The fit before the change (17f27ae, kept byte-identical as tests/cleo/fixtures/fit_fusion_17f27ae.R) and the new script
run on the same inputs: fusion_cv.tsv and fusion_fit.rds must be IDENTICAL (the extra evaluations come after the
optimiser and change nothing), with and without fold-parallel workers, and when the rule does not declare the new output
(the output is optional). The new table is checked against an independent computation in plain rags2ridges:
fused losses = ridgeP.fused at the chosen penalty; no-fusion losses = a SEPARATE ridgeP per donor at lambda_min x n /
n_train (what ridgeP.fused with a zero fusion penalty is: checked here to 1e-12), and the fused losses sum exactly to
the CV loss."""
import hashlib
import os
import subprocess

import numpy as np
import pandas as pd
import pytest
import yaml

from cleo_helpers import RSCRIPT, run_r_rule, write_parquet

HERE = os.path.dirname(os.path.abspath(__file__))
OLD = os.path.join(HERE, "fixtures", "fit_fusion_17f27ae.R")
OLD_MD5 = "754afcfcff79efc4fabadac8dc22b5b4"
FEATS = ["TF1", "TF2", "GA", "GB", "GC", "chr1_101_600", "chr1_2001_2500", "chr2_11_510"]
SMPS = {"A1": 50, "A2": 60, "A3": 70}
K = 5


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


@pytest.fixture(scope="module")
def fus(tmp_path_factory):
    d = str(tmp_path_factory.mktemp("fg"))
    T = os.path.join(d, "tmp")
    rng = np.random.default_rng(3)
    p = len(FEATS)
    om = np.eye(p)
    for i, j in [(0, 2), (0, 5), (1, 3), (2, 5), (3, 6), (4, 7)]:
        om[i, j] = om[j, i] = 0.3
    cov = np.linalg.inv(om)
    mats = {}
    for s, n in SMPS.items():
        y = rng.multivariate_normal(np.zeros(p), cov, size=n)
        y = (y - y.mean(0)) / y.std(0, ddof=1)
        df = pd.DataFrame(y, columns=FEATS)
        df.insert(0, "metacell", [f"{s}_mc{i}" for i in range(n)])
        mats[s] = os.path.join(d, f"{s}.feature_matrix.parquet")
        write_parquet(df, mats[s])
    prior = os.path.join(d, "prior_edges.tsv")
    pd.DataFrame([("TF1", "GA", "x", 1), ("TF1", "chr1_101_600", "x", 1), ("GA", "chr1_101_600", "x", 1)],
                 columns=["node_1", "node_2", "sources", "n_sources"]).to_csv(prior, sep="\t", index=False)
    st = os.path.join(d, "prior_strength.yaml")
    yaml.safe_dump(dict(group="A", prior="real", target_type="prior", a=0.02, b=0.98, choice_rule="best"), open(st, "w"))
    ridge, folds = [], []
    for s in SMPS:
        r, f = os.path.join(d, "ridge", f"{s}.ridge.tsv"), os.path.join(d, "ridge", f"{s}.folds.tsv")
        rc, log = run_r_rule("tune_ridge.R", T, "cleo_tune_ridge", dict(matrix=mats[s], prior=prior, strength=st), dict(lam=r, folds=f),
                             dict(k_fold=K, lambda_grid=dict(min=0.01, max=1e4, n=15)), dict(group="A", prior="real", sample=s))
        assert rc == 0, log
        ridge.append(r); folds.append(f)
    ins = dict(matrices=[mats[s] for s in SMPS], ridge=ridge, folds=folds, prior=prior, strength=st)
    par = dict(lambda_fusion_range=dict(min=0.1, max=1000), maxit=200, samples=list(SMPS))
    out, logs = {}, {}
    old_src = open(OLD).read()
    for tag, th, src, gain in (("old", 1, old_src, False), ("new", 1, None, True), ("new_t3", 3, None, True), ("new_undeclared", 1, None, False)):
        o = dict(fit=os.path.join(d, tag, "fusion_fit.rds"), cv=os.path.join(d, tag, "fusion_cv.tsv"))
        if gain:
            o["cv_per_sample"] = os.path.join(d, tag, "fusion_cv_per_sample.tsv")
        rc, log = run_r_rule("fit_fusion.R", T, "cleo_fit_fusion", ins, o, par, dict(group="A", prior="real"), threads=th, src=src)
        assert rc == 0, log
        out[tag], logs[tag] = o, log
    return dict(d=d, out=out, logs=logs, mats=mats, ridge=ridge, folds=folds, prior=prior)


def test_fixture_is_the_old_script():
    assert md5(OLD) == OLD_MD5


def test_existing_outputs_are_identical_to_the_old_script(fus):
    o = fus["out"]
    for tag in ("new", "new_t3", "new_undeclared"):
        assert md5(o[tag]["cv"]) == md5(o["old"]["cv"]), tag
        code = f'a <- readRDS("{o["old"]["fit"]}"); b <- readRDS("{o[tag]["fit"]}"); cat(identical(a, b))'
        r = subprocess.run([RSCRIPT, "-e", code], capture_output=True, text=True)
        assert r.stdout.strip() == "TRUE", (tag, r.stdout, r.stderr)
    assert not os.path.exists(os.path.join(fus["d"], "new_undeclared", "fusion_cv_per_sample.tsv"))   # not declared, not made
    assert "Per-donor held-out fusion gain" not in fus["logs"]["new_undeclared"]


def test_per_sample_table_identical_with_parallel_folds(fus):
    o = fus["out"]
    assert open(o["new"]["cv_per_sample"], "rb").read() == open(o["new_t3"]["cv_per_sample"], "rb").read()
    assert "3 worker(s) for 5 folds" in fus["logs"]["new_t3"]


def test_fused_losses_sum_exactly_to_the_cv_loss(fus):
    for tag in ("new", "new_t3"):
        assert "fused losses vs the CV loss: EXACT (bit-identical)" in fus["logs"][tag], tag
    g = pd.read_csv(fus["out"]["new"]["cv_per_sample"], sep="\t", dtype={"fold": str})
    cv = pd.read_csv(fus["out"]["new"]["cv"], sep="\t")
    assert g[g.fold != "all"].loss_fused.sum() == pytest.approx(cv.cv_loss.iloc[0], rel=1e-12)
    assert (g.lambda_fusion == cv.lambda_fusion.iloc[0]).all()


def test_table_layout_and_totals(fus):
    g = pd.read_csv(fus["out"]["new"]["cv_per_sample"], sep="\t", dtype={"fold": str})
    assert list(g.columns) == ["sample", "fold", "n_heldout_metacells", "loss_fused", "loss_no_fusion", "gain", "gain_per_metacell",
                               "lambda_fusion", "n_failed_folds_fused", "n_failed_folds_no_fusion"]
    assert len(g) == len(SMPS) * (K + 1)
    for s, n in SMPS.items():
        x = g[g["sample"] == s]
        f, a = x[x.fold != "all"], x[x.fold == "all"].iloc[0]
        assert list(f.fold) == [str(i) for i in range(1, K + 1)] and a.n_heldout_metacells == n == f.n_heldout_metacells.sum()
        assert a.loss_fused == pytest.approx(f.loss_fused.sum(), rel=1e-12) and a.loss_no_fusion == pytest.approx(f.loss_no_fusion.sum(), rel=1e-12)
    assert np.allclose(g.gain, g.loss_no_fusion - g.loss_fused, rtol=0, atol=1e-9)
    assert np.allclose(g.gain_per_metacell, g.gain / g.n_heldout_metacells)
    assert (g.n_failed_folds_fused == 0).all() and (g.n_failed_folds_no_fusion == 0).all()


INDEP = r'''
suppressPackageStartupMessages({ library(rags2ridges); library(data.table) })
a <- commandArgs(TRUE); smps <- strsplit(a[1], ",")[[1]]; mats <- strsplit(a[2], ",")[[1]]; rid <- strsplit(a[3], ",")[[1]]
fol <- strsplit(a[4], ",")[[1]]; lf <- as.numeric(a[5]); out <- a[6]
Y <- lapply(mats, function(m) { d <- as.data.frame(arrow::read_parquet(m)); x <- as.matrix(d[, -1]); rownames(x) <- d$metacell; x })
p <- ncol(Y[[1]]); A <- matrix(0, p, p, dimnames = list(colnames(Y[[1]]), colnames(Y[[1]])))
for (e in list(c("TF1", "GA"), c("TF1", "chr1_101_600"), c("GA", "chr1_101_600"))) { A[e[1], e[2]] <- 1; A[e[2], e[1]] <- 1 }
Q <- 0.02 * (diag(rowSums(A)) - A) + 0.98 * diag(p)
lam <- sapply(rid, function(r) fread(r)$lambda_min[1]); n <- sapply(Y, nrow); G <- length(Y)
fid <- lapply(fol, function(f) fread(f)$fold_id); k <- max(unlist(fid))
nll <- function(P, S) -as.numeric(determinant(P, logarithm = TRUE)$modulus) + sum(S * P)
res <- NULL; eq0 <- 0
for (i in seq_len(k)) {
  Ytr <- mapply(function(y, f) y[f != i, , drop = FALSE], Y, fid, SIMPLIFY = FALSE)
  L <- matrix(lf, G, G); diag(L) <- n * lam
  Pf <- ridgeP.fused(Slist = lapply(Ytr, covML), ns = sapply(Ytr, nrow), Tlist = replicate(G, Q, simplify = FALSE), lambda = L, maxit = 200L, verbose = FALSE)
  L0 <- L; L0[row(L0) != col(L0)] <- 0
  P0 <- ridgeP.fused(Slist = lapply(Ytr, covML), ns = sapply(Ytr, nrow), Tlist = replicate(G, Q, simplify = FALSE), lambda = L0, maxit = 200L, verbose = FALSE)
  for (g in seq_len(G)) {
    Yte <- Y[[g]][fid[[g]] == i, , drop = FALSE]; Ste <- crossprod(Yte) / nrow(Yte)
    Ps <- ridgeP(covML(Ytr[[g]]), lambda = lam[g] * n[g] / nrow(Ytr[[g]]), target = Q, type = "Alt")   # a SEPARATE fit
    eq0 <- max(eq0, max(abs(P0[[g]] - Ps)))
    res <- rbind(res, data.table(sample = smps[g], fold = as.character(i), loss_fused = nrow(Yte) * nll(Pf[[g]], Ste),
                                 loss_no_fusion = nrow(Yte) * nll(Ps, Ste)))
  }
}
fwrite(res, out, sep = "\t"); cat(sprintf("%.3e", eq0))
'''


def test_losses_match_an_independent_computation_and_zero_fusion_is_separate_fits(fus, tmp_path):
    g = pd.read_csv(fus["out"]["new"]["cv_per_sample"], sep="\t", dtype={"fold": str})
    lf = g.lambda_fusion.iloc[0]
    scr = tmp_path / "indep.R"; scr.write_text(INDEP)
    res = tmp_path / "indep.tsv"
    p = subprocess.run([RSCRIPT, str(scr), ",".join(SMPS), ",".join(fus["mats"][s] for s in SMPS), ",".join(fus["ridge"]),
                        ",".join(fus["folds"]), repr(float(lf)), str(res)], capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    assert float(p.stdout.strip()) < 1e-12          # ridgeP.fused with zero fusion = separate ridgeP fits per donor
    ind = pd.read_csv(res, sep="\t", dtype={"fold": str})
    m = g[g.fold != "all"].merge(ind, on=["sample", "fold"], suffixes=("", "_ind"))
    assert len(m) == len(SMPS) * K
    np.testing.assert_allclose(m.loss_fused, m.loss_fused_ind, rtol=1e-9)
    np.testing.assert_allclose(m.loss_no_fusion, m.loss_no_fusion_ind, rtol=1e-9)
    assert (g[g.fold == "all"].gain != 0).all()      # fusion changes every donor's held-out loss
