"""Calibration safety by the CALLING rule (cleo.calibration.safety_mode perm).
SYNTHETIC data only (tests/cleo/test_perm_null.py's inputs), seed 42.

Checks:
  1. perm_lib.R perm_null_ridge_expected = perm_null.R's sample null exactly (same seed key, shuffles, fits, counts).
  2. lfdr mode: calibration table, calibration_summary.tsv and prior_strength.yaml BYTE-IDENTICAL to the code before
     the change (git f1132de, vendored here as text from git when available).
  3. perm mode: every a's edge_cut_perm recomputed INDEPENDENTLY here (shuffles with the script's seed, rags2ridges with
     the identity target at that a's best lambda, FDR = E / R with the running minimum, by hand); edge_cut / safe = the
     perm columns; the lfdr columns kept; the cache (one null per distinct best lambda, the cost line).
  4. the safe rule at the boundary (strict <; Inf = safe), and choose_prior_strength picks by the PERM safety when
     lfdr and perm disagree (toy tables).
  5. fail hard: bad safety_mode / n_perm / network_fdr / mixed tables -> CLEO-E517.
  6. end to end: at the chosen a, the calibration's perm edge cut = the calling step's cutoff_abs_pcor of the
     single-sample network (calibrate -> choose -> tune_ridge -> build_sample_network -> perm_null -> call_network).
"""
import os
import subprocess

import numpy as np
import pandas as pd
import pytest
import yaml

from cleo_helpers import REPO, RSCRIPT, SCRIPTS, run_r_rule
from test_perm_null import FEATS, r, write_inputs

GRID = dict(min=0.05, max=50, n=12)
A_GRID = [0, 0.001, 0.002, 0.05, 0.1, 0.2]
OLD_REV = "f1132de"           # the last commit before the change


def calib_params(mode="perm", safety_n=20, **kw):
    p = dict(a_grid=A_GRID, k_fold=5, lfdr_cut=0.5, safety_margin=0.9, lambda_grid=GRID)     # = the params in older versions
    if mode != "old":                    # "old": no safety key at all = what the rule passes in lfdr mode
        p.update(safety_mode=mode)
        if mode != "lfdr":
            p.update(key_root="05_cleo", safety_n_perm=safety_n, n_perm=500, network_fdr=0.15, calling_mode="perm_noprior",
                     seed=42, group_samples=["S1", "S2"])
    p.update(kw)
    return p


def calibrate(d, out, sample="S1", src=None, **kw):
    o = f"{out}/{sample}.calibration.tsv"
    rc, log = run_r_rule("calibrate_prior.R", f"{out}/tmp", "cleo_calibrate_prior",
                         dict(matrix=f"{d}/{sample}.parquet", prior=f"{d}/prior_edges.tsv"), [o], calib_params(**kw),
                         dict(group="A", prior="real", sample=sample), src=src)
    return rc, log, o


def choose(tables, out, src=None, mode="lfdr"):
    """mode = the configured safety_mode as the choose rules pass it: perm -> safety_mode="perm"; lfdr -> no key
    (the params of f1132de)."""
    o = dict(strength=f"{out}/prior_strength.yaml", summary=f"{out}/calibration_summary.tsv")
    p = dict(choice_rule="best")
    if mode == "perm":
        p.update(safety_mode="perm")
    rc, log = run_r_rule("choose_prior_strength.R", f"{out}/tmp", "cleo_choose_prior_strength", dict(tables=tables), o,
                         p, dict(group="A", prior="real"), src=src)
    return rc, log, o


def old_source(name):
    p = subprocess.run(["git", "-C", REPO, "show", f"{OLD_REV}:workflow/scripts/05_cleo/{name}"], capture_output=True, text=True)
    if p.returncode != 0:
        pytest.skip(f"git revision {OLD_REV} not available (squashed repo): {p.stderr.strip()}")
    return p.stdout


@pytest.fixture(scope="module")
def syn(tmp_path_factory):
    return write_inputs(str(tmp_path_factory.mktemp("calperm")))


@pytest.fixture(scope="module")
def perm_run(syn, tmp_path_factory):
    out = str(tmp_path_factory.mktemp("perm_run"))
    rc, log, o = calibrate(syn, out, safety_n=25)
    assert rc == 0, log
    return log, pd.read_csv(o, sep="\t"), o


# ── 1. the helper = perm_null.R's sample null ────────────────────────────────────────────────────────────────────────
def test_helper_equals_perm_null_sample(syn, tmp_path):
    from test_perm_null import LAM, run_null
    rc, log, o = run_null(syn, str(tmp_path / "n"), B=30, block=False)
    assert rc == 0, log
    # fit_ridge / to_pcor as cleo_common.R defines them (that file needs a snakemake object to be sourced)
    out = r(f'library(arrow); to_pcor <- function(P) {{ m <- -cov2cor(P); diag(m) <- 1; m }}; '
            f'fit_ridge <- function(S, lambda, Q) tryCatch(ridgeP(S, lambda = lambda, target = Q, type = "Alt"), error = function(e) NULL); '
            f'x <- as.data.frame(read_parquet("{syn}/S1.parquet")); Y <- as.matrix(x[, -1]); '
            f'e <- fread(cmd = "gzip -dc {syn}/S1/edges.tsv.gz"); nl <- fread(cmd = "gzip -dc {o["null"]}"); '
            f'sd <- perm_seed(42, perm_sample_key("05_cleo", "A", "real", "S1")); '
            f'ex <- perm_null_ridge_expected(Y, {LAM}, list(abs(e$pcor)), 30, sd$seed); '
            f'cat("KEY", sd$key, "\\n"); cat("DIFF", max(abs(ex[[1]] - nl$null_exp)), "\\n")')
    assert "KEY 05_cleo|A|real|sample_S1|main" in out
    assert float(out.split("DIFF")[1].split()[0]) < 1e-9, out             # the same counts (null.tsv.gz is text: 15 digits)


# ── 2. lfdr mode = the old code, byte for byte ───────────────────────────────────────────────────────────────────────
def test_lfdr_mode_byte_identical_to_old_code(syn, tmp_path):
    old_cal, old_cho = old_source("calibrate_prior.R"), old_source("choose_prior_strength.R")
    tabs = {"new": [], "old": []}
    for s in ("S1", "S2"):
        rc, log, o = calibrate(syn, str(tmp_path / "new"), sample=s, mode="lfdr")
        assert rc == 0, log
        assert "safety_mode lfdr" in log and "PERM SAFETY" not in log
        tabs["new"].append(o)
        rc, log, o2 = calibrate(syn, str(tmp_path / "new_noparam"), sample=s, mode="old")   # the rule's lfdr-mode params
        assert rc == 0 and "safety_mode lfdr" in log, log
        assert open(o, "rb").read() == open(o2, "rb").read()
        rc, log, o = calibrate(syn, str(tmp_path / "old"), sample=s, src=old_cal)
        assert rc == 0, log
        tabs["old"].append(o)
    for a, b in zip(tabs["new"], tabs["old"]):
        assert open(a, "rb").read() == open(b, "rb").read(), (a, b)
    rc, log, on = choose(tabs["new"], str(tmp_path / "new"))
    assert rc == 0, log
    rc, log, oo = choose(tabs["old"], str(tmp_path / "old"), src=old_cho)
    assert rc == 0, log
    for k in ("strength", "summary"):
        assert open(on[k], "rb").read() == open(oo[k], "rb").read(), k
    # the new choose reads OLD tables (no safety_mode column) as lfdr tables
    rc, log, _ = choose(tabs["old"], str(tmp_path / "mixed_old"))
    assert rc == 0 and "safety mode of the calibration tables: lfdr" in log, log


# ── 3. perm mode: recomputed independently ───────────────────────────────────────────────────────────────────────────
def test_perm_cut_recomputed_independently(syn, perm_run):
    log, t, _ = perm_run
    B = 25
    code = (f'library(arrow); x <- as.data.frame(read_parquet("{syn}/S1.parquet")); Y <- as.matrix(x[, -1]); p <- ncol(Y); ut <- upper.tri(diag(p)); '
            f'pe <- fread("{syn}/prior_edges.tsv"); feats <- colnames(Y); A <- matrix(0, p, p, dimnames = list(feats, feats)); '
            'A[cbind(pe$node_1, pe$node_2)] <- 1; A[cbind(pe$node_2, pe$node_1)] <- 1; '
            'pc <- function(P) { m <- -cov2cor(P); m[ut] }; '
            f'tab <- fread("{perm_run[2]}"); seed <- perm_seed(42, "05_cleo|A|real|sample_S1|main")$seed; '
            'for (j in seq_len(nrow(tab))) { a <- tab$a[j]; lam <- tab$best_lambda[j]; '
            '  Q <- a * (diag(rowSums(A)) - A) + (1 - a) * diag(p); w <- abs(pc(ridgeP(covML(Y), lambda = lam, target = Q, type = "Alt"))); '
            f'  set.seed(seed); nul <- sapply(1:{B}, function(b) abs(pc(ridgeP(covML(apply(Y, 2, sample)), lambda = lam, target = diag(p), type = "Alt")))); '
            '  ts <- sort(unique(w), decreasing = TRUE); E <- sapply(ts, function(t) sum(nul >= t)) / ' + str(B) + '; R <- sapply(ts, function(t) sum(w >= t)); '
            '  q <- rev(cummin(rev(pmin(1, E / R)))); cut <- if (any(q <= 0.15)) min(ts[q <= 0.15]) else Inf; '
            '  cat("ROW", a, sprintf("%.15g", cut), sum(w >= cut), "\\n") }')
    p = subprocess.run([RSCRIPT, "-e", "suppressPackageStartupMessages({library(data.table); library(rags2ridges)}); "
                        f'source("{os.path.join(SCRIPTS, "perm_lib.R")}"); ' + code], capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    rows = [l.split()[1:] for l in p.stdout.splitlines() if l.startswith("ROW")]
    assert len(rows) == len(t)
    for (a, cut, n), (_, row) in zip(rows, t.iterrows()):
        assert float(a) == row.a
        assert float(cut) == pytest.approx(row.edge_cut_perm, rel=0, abs=1e-12), (a, cut, row.edge_cut_perm)
        if np.isfinite(float(cut)):
            assert int(n) == row.perm_n_above
    # the active columns are the perm ones; the lfdr ones are kept beside them
    assert (t.safety_mode == "perm").all()
    assert np.allclose(t.edge_cut, t.edge_cut_perm) and (t.safe == t.safe_perm).all()
    assert (t.safe_perm == (t.builtin_prior_pcor_max < 0.9 * t.edge_cut_perm)).all()
    assert (t.safe_lfdr == (t.builtin_prior_pcor_max < 0.9 * t.edge_cut_lfdr)).all()
    assert (t.perm_n_perm == B).all() and (t.perm_network_fdr == 0.15).all()
    assert "TEST OVERRIDE" in log


def test_perm_cache_one_null_per_distinct_lambda(perm_run):
    log, t, _ = perm_run
    k = t.best_lambda.nunique()
    assert k < len(t), "the toy grid should give repeated best lambdas (tiny a values)"
    assert f"PERM SAFETY COST: {k} distinct best lambda value(s) over {len(t)} a values -> {k} x 25 = {k * 25} null refits" in log
    assert sum(1 for l in log.splitlines() if l.startswith("NULL   lambda")) == k
    assert "CACHE: one null for" in log


def test_lfdr_and_perm_cuts_differ_on_toy_data(perm_run):
    _, t, _ = perm_run
    assert (np.abs(t.edge_cut_perm - t.edge_cut_lfdr) > 1e-6).any()


# ── 4. the safe rule at the boundary; choose by perm safety ──────────────────────────────────────────────────────────
def test_safe_rule_boundary():
    out = r(f'snakemake <- NULL; calib_safe <- NULL; '
            f'src <- readLines("{os.path.join(SCRIPTS, "cleo_common.R")}"); i <- grep("^calib_safe <-", src); eval(parse(text = src[i])); '
            'cat(calib_safe(0.25, 0.5, 0.5), calib_safe(0.2499999, 0.5, 0.5), calib_safe(0.3, 0.9, Inf), calib_safe(0, 0.9, 0.01), '
            'calib_safe(c(0.1, 0.1), 0.5, c(0.2, 0.2000001)), "\\n")')
    assert out.split() == ["FALSE", "TRUE", "TRUE", "TRUE", "FALSE", "TRUE"]


def _toy_table(s, safe_perm, cut_perm, cut_lfdr, nll):
    a = [0, 0.01, 0.02, 0.05]
    return pd.DataFrame(dict(
        sample=s, a=a, b=[1 - x for x in a], best_lambda=1.0, lambda_at_grid_edge=False, min_mean_nll=nll, se_nll=0.1,
        builtin_prior_pcor_max=a, lfdr_edges=10, lfdr_prior_edges=1, lfdr_eta0=0.9, edge_cut=cut_perm, safety_margin=0.9,
        safe=safe_perm, n_failed_fits=0, n_lambda_excluded=0,
        per_fold_nll=[",".join(str(v + 0.01 * k) for k in range(3)) for v in nll],
        delta_nll_vs_noprior=[v - nll[0] for v in nll], safety_mode="perm", edge_cut_lfdr=cut_lfdr,
        safe_lfdr=[x < 0.9 * c for x, c in zip(a, cut_lfdr)], edge_cut_perm=cut_perm, perm_n_above=5,
        perm_expected_null=0.5, perm_estimated_fdr=0.1, safe_perm=safe_perm, perm_network_fdr=0.15, perm_n_perm=20,
        perm_seed=1, perm_seed_offset=1))


def test_choose_uses_perm_safety_when_rules_disagree(tmp_path):
    # lfdr cut 0.02 -> a = 0.02, 0.05 unsafe by lfdr; perm cut 0.06 -> a = 0.02 safe by perm in BOTH samples, a = 0.05
    # safe in S1 only. NLL best at 0.05, then 0.02: the choice must be a = 0.02 (safe in every sample BY PERM).
    d = str(tmp_path)
    nll = [100.0, 99.0, 98.0, 97.0]
    t1 = _toy_table("S1", [True, True, True, True], [0.06, 0.06, 0.06, 0.06], [0.02] * 4, nll)
    t2 = _toy_table("S2", [True, True, True, False], [0.06, 0.06, 0.06, 0.05], [0.02] * 4, nll)
    fs = []
    for t in (t1, t2):
        f = f"{d}/{t['sample'][0]}.calibration.tsv"; t.to_csv(f, sep="\t", index=False); fs.append(f)
    rc, log, o = choose(fs, d, mode="perm")
    assert rc == 0, log
    st = yaml.safe_load(open(o["strength"]))
    assert st["a"] == 0.02 and st["safety_mode"] == "perm"
    assert st["safe_a"] == [0, 0.01, 0.02] and st["safe_a_lfdr"] == [0, 0.01]
    s = pd.read_csv(o["summary"], sep="\t")
    assert list(s.safe_all_samples) == [True, True, True, False]
    assert list(s.safe_lfdr_all_samples) == [True, True, False, False]
    assert list(s.edge_cut_perm_min) == [0.06, 0.06, 0.06, 0.05] and list(s.edge_cut_min) == [0.06, 0.06, 0.06, 0.05]
    assert "Safety by the permutation cut (active)" in log


# ── 5. fail hard ─────────────────────────────────────────────────────────────────────────────────────────────────────
@pytest.mark.parametrize("kw,what", [(dict(safety_mode="local"), "safety_mode"), (dict(safety_mode=None), "safety_mode"),
                                     (dict(safety_n_perm=0), "safety_n_perm"), (dict(safety_n_perm=2.5), "safety_n_perm"),
                                     (dict(safety_n_perm=None, n_perm="abc"), "cleo.calling.n_perm"),
                                     (dict(network_fdr=1.5), "network_fdr"), (dict(seed=None), "seed")])
def test_fail_hard_on_bad_settings(syn, tmp_path, kw, what):
    rc, log, _ = calibrate(syn, str(tmp_path), **kw)
    assert rc != 0 and "[CLEO-E517]" in log and what in log, log[-1500:]


def test_fail_hard_on_mixed_modes(tmp_path):
    d = str(tmp_path)
    nll = [100.0, 99.0, 98.0, 97.0]
    t1 = _toy_table("S1", [True] * 4, [0.06] * 4, [0.03] * 4, nll)
    t2 = _toy_table("S2", [True] * 4, [0.06] * 4, [0.03] * 4, nll)
    old_cols = list(t2.columns[:list(t2.columns).index("delta_nll_vs_noprior") + 1])
    t1.to_csv(f"{d}/S1.calibration.tsv", sep="\t", index=False)
    t2[old_cols].to_csv(f"{d}/S2.calibration.tsv", sep="\t", index=False)     # an lfdr (old-format) table
    rc, log, _ = choose([f"{d}/S1.calibration.tsv", f"{d}/S2.calibration.tsv"], d, mode="perm")
    assert rc != 0 and "[CLEO-E517]" in log and "S1.calibration.tsv = perm" in log and "S2.calibration.tsv = lfdr" in log


def test_configured_mode_must_match_tables(tmp_path):
    nll = [100.0, 99.0, 98.0, 97.0]
    t = _toy_table("S1", [True] * 4, [0.06] * 4, [0.03] * 4, nll)
    old_cols = list(t.columns[:list(t.columns).index("delta_nll_vs_noprior") + 1])
    perm_f, lfdr_f = str(tmp_path / "perm.S1.calibration.tsv"), str(tmp_path / "lfdr.S1.calibration.tsv")
    t.to_csv(perm_f, sep="\t", index=False)
    t[old_cols].to_csv(lfdr_f, sep="\t", index=False)                      # an lfdr (old-format) table
    for tab, mode, other in ((perm_f, "lfdr", "perm"), (lfdr_f, "perm", "lfdr")):   # mismatch, both directions
        rc, log, o = choose([tab], str(tmp_path / f"cfg_{mode}"), mode=mode)
        assert rc != 0 and "[CLEO-E517]" in log, log[-1500:]
        assert f"safety_mode is {mode} but" in log and f"made in {other} mode" in log and "--forcerun cleo_calibrate_prior" in log
        assert not os.path.exists(o["strength"])
    for tab, mode in ((perm_f, "perm"), (lfdr_f, "lfdr")):                  # match -> runs
        rc, log, o = choose([tab], str(tmp_path / f"ok_{mode}"), mode=mode)
        assert rc == 0, log[-1500:]
        assert f"safety mode of the calibration tables: {mode}" in log and os.path.exists(o["strength"])


def test_choose_rule_params_perm_only():                              # lfdr-mode params = f1132de's
    for smk in ("05_cleo.smk",):
        src = open(os.path.join(REPO, "workflow", "rules", smk)).read()
        rule = "cleo_choose_prior_strength"
        body = src.split(f"rule {rule}:")[1].split("\nrule ")[0]
        assert "**choose_safety_params()" in body, smk
    src = open(os.path.join(REPO, "workflow", "rules", "05_cleo.smk")).read()
    assert 'return dict(safety_mode="perm") if CALIB_PERM else {}' in src


def test_registry_and_docs_have_e517():
    reg = yaml.safe_load(open(os.path.join(REPO, "workflow", "scripts", "common", "error_registry.yaml")))
    assert "E517" in reg and "safety_mode" in reg["E517"]["fix"]
    assert '<a id="e517"></a>' in open(os.path.join(REPO, "docs", "ERRORS.md")).read()


# ── 6. end to end: the calibration's cut at the chosen a = the calling cutoff of the single-sample network ───────────
def test_chosen_a_cut_equals_calling_cutoff(syn, tmp_path):
    B = 20
    d = str(tmp_path)
    rc, log, cal = calibrate(syn, d, safety_n=B)
    assert rc == 0, log
    rc, log, ch = choose([cal], d, mode="perm")
    assert rc == 0, log
    st = yaml.safe_load(open(ch["strength"]))
    t = pd.read_csv(cal, sep="\t")
    row = t[t.a == st["a"]].iloc[0]
    sf = f"{syn}/features.tsv"
    pe = f"{syn}/prior_edges.tsv"
    rid = dict(lam=f"{d}/ridge/S1.ridge.tsv", folds=f"{d}/ridge/S1.folds.tsv")
    rc, log = run_r_rule("tune_ridge.R", f"{d}/tmp", "cleo_tune_ridge", dict(matrix=f"{syn}/S1.parquet", prior=pe, strength=ch["strength"]),
                         rid, dict(k_fold=5, lambda_grid=GRID), dict(group="A", prior="real", sample="S1"))
    assert rc == 0, log
    assert pd.read_csv(rid["lam"], sep="\t").lambda_min[0] == row.best_lambda      # same grid, folds, CV, target
    sn = dict(edges=f"{d}/sn/edges.tsv.gz", summary=f"{d}/sn/network_summary.tsv", graph=f"{d}/sn/network.graphml")
    rc, log = run_r_rule("build_sample_network.R", f"{d}/tmp", "cleo_build_sample_network",
                         dict(matrix=f"{syn}/S1.parquet", ridge=rid["lam"], prior=pe, strength=ch["strength"], features=sf), sn,
                         dict(p_cuts=[0.5, 0.9], group_samples=["S1", "S2"], calling_mode="perm_noprior"), dict(group="A", prior="real", sample="S1"))
    assert rc == 0, log
    nul = dict(null=f"{d}/null/null.tsv.gz", summary=f"{d}/null/null_summary.tsv")
    rc, log = run_r_rule("perm_null.R", f"{d}/tmp", "cleo_perm_null",
                         dict(edges=sn["edges"], summary=sn["summary"], matrices=[f"{syn}/S1.parquet"], ridge=[rid["lam"]], prior=pe,
                              strength=ch["strength"], features=sf), nul,
                         dict(unit="sample", samples=["S1"], key_root="05_cleo", n_perm=B, block_null=False, block_n_perm=B, seed=42, maxit=1000),
                         dict(group="A", prior="real", sample="S1"))
    assert rc == 0, log
    assert pd.read_csv(nul["summary"], sep="\t").seed[0] == row.perm_seed                    # the same null
    co = {k: f"{d}/call/{v}" for k, v in dict(edges="called_edges.tsv.gz", pagerank="pagerank.tsv", summary="summary.tsv",
                                               paths="paths.tsv.gz", block="block_null.tsv", block_edges="block_edges.tsv.gz",
                                               pairs_q="pairs_q.tsv.gz").items()}
    spec = dict(source="S1", kind="sample", pcor_col="pcor", p_col="p_nonnull", p_raw_col="p_nonnull", members=[], floor=False, summary_network="S1")
    rc, log = run_r_rule("call_network.R", f"{d}/tmp", "cleo_call_network",
                         dict(null=nul["null"], null_summary=nul["summary"], edges=sn["edges"], summary=sn["summary"], features=sf,
                              prior=pe, strength=ch["strength"]), co,
                         dict(block_null=False, max_paths=1000, spec=spec, mode="perm_noprior", threshold=0.15, consensus_min_samples="all",
                              lfdr_cut=0.5, safety_margin=0.9, damping=0.85),
                         dict(group="A", prior="real", call="perm0.15", network="single_S1"))
    assert rc == 0, log
    cs = pd.read_csv(co["summary"], sep="\t").iloc[0]
    if np.isfinite(row.edge_cut_perm):
        assert cs.cutoff_abs_pcor == pytest.approx(row.edge_cut_perm, rel=0, abs=1e-12)
        assert cs.n_above_cutoff == row.perm_n_above
    else:
        assert pd.isna(cs.cutoff_abs_pcor)


# ── safety mode checks ───────────────────────────────────────────────────────────────────────────────────────────────
def test_perm_with_non_perm_calling_mode_fails(syn, tmp_path):
    for cm in ("global_fdr", "local_p"):
        rc, log, _ = calibrate(syn, str(tmp_path / cm), calling_mode=cm)
        assert rc != 0 and "[CLEO-E517]" in log and "safety_mode: lfdr" in log and cm in log, log[-1500:]
    rc, log, _ = calibrate(syn, str(tmp_path / "lfdr_gfdr"), mode="lfdr", calling_mode="global_fdr")   # lfdr: unaffected
    assert rc == 0, log


def test_nothing_called_is_safe_but_warned(tmp_path):
    d = write_inputs(str(tmp_path / "noise"), signal=False)
    rc, log, o = calibrate(d, str(tmp_path / "out"), safety_n=25)
    assert rc == 0, log
    t = pd.read_csv(o, sep="\t")
    none = t[t.perm_n_above == 0]
    assert len(none) and np.isinf(none.edge_cut_perm).all() and none.safe.all()
    assert "[CLEO-W517]" in log
    if 0 in set(none.a):
        assert "Also at a = 0 (NO prior)" in log
    else:
        pytest.fail("the noise toy should call nothing at a = 0")


def test_fdrtool_failure_perm_goes_on_lfdr_stops(syn, tmp_path):     # fault injected into a copy of the script
    src = open(os.path.join(SCRIPTS, "calibrate_prior.R")).read()
    hook = 'source(file.path(snakemake@scriptdir, "perm_lib.R"))\n'
    assert hook in src
    bad = src.replace(hook, hook + 'p_nonnull <- function(w) stop("injected fdrtool failure")\n')
    rc, log, o = calibrate(syn, str(tmp_path / "perm"), src=bad)
    assert rc == 0 and "[CLEO-W518]" in log, log[-1500:]
    t = pd.read_csv(o, sep="\t")
    assert t.edge_cut_lfdr.isna().all() and t.lfdr_edges.isna().all() and t.edge_cut_perm.notna().all()
    rc, log, _ = choose([o], str(tmp_path / "perm"), mode="perm")
    assert rc == 0, log
    rc, log, _ = calibrate(syn, str(tmp_path / "lfdr"), mode="lfdr", src=bad)
    assert rc != 0 and "injected fdrtool failure" in log


def test_one_sample_group_cut_equals_ridge_network_call(syn, tmp_path):
    B = 20
    d = str(tmp_path)
    rc, log, cal = calibrate(syn, d, safety_n=B, group_samples=["S1"])
    assert rc == 0, log
    assert "key '05_cleo|A|real|group|main'" in log and "calling null of ridge_S1" in log
    rc, log, ch = choose([cal], d, mode="perm")
    assert rc == 0, log
    st = yaml.safe_load(open(ch["strength"]))
    row = pd.read_csv(cal, sep="\t").set_index("a").loc[st["a"]]
    sf, pe = f"{syn}/features.tsv", f"{syn}/prior_edges.tsv"
    rid = dict(lam=f"{d}/ridge/S1.ridge.tsv", folds=f"{d}/ridge/S1.folds.tsv")
    rc, log = run_r_rule("tune_ridge.R", f"{d}/tmp", "cleo_tune_ridge", dict(matrix=f"{syn}/S1.parquet", prior=pe, strength=ch["strength"]),
                         rid, dict(k_fold=5, lambda_grid=GRID), dict(group="A", prior="real", sample="S1"))
    assert rc == 0, log
    net = dict(edges=f"{d}/net/edges.tsv.gz", summary=f"{d}/net/network_summary.tsv", graph=f"{d}/net/network.graphml")
    rc, log = run_r_rule("build_network.R", f"{d}/tmp", "cleo_build_network",
                         dict(fit=[], matrices=[f"{syn}/S1.parquet"], ridge=[rid["lam"]], prior=pe, strength=ch["strength"], features=sf), net,
                         dict(p_cuts=[0.5, 0.9], samples=["S1"], consensus_min_samples="all", calling_mode="perm_noprior"), dict(group="A", prior="real"))
    assert rc == 0, log
    nul = dict(null=f"{d}/null/null.tsv.gz", summary=f"{d}/null/null_summary.tsv")
    rc, log = run_r_rule("perm_null.R", f"{d}/tmp", "cleo_perm_null",
                         dict(edges=net["edges"], summary=net["summary"], fit=[], matrices=[f"{syn}/S1.parquet"], ridge=[rid["lam"]], prior=pe,
                              strength=ch["strength"], features=sf), nul,
                         dict(unit="group", samples=["S1"], key_root="05_cleo", n_perm=B, block_null=False, block_n_perm=B, seed=42, maxit=1000),
                         dict(group="A", prior="real"))
    assert rc == 0, log
    assert pd.read_csv(nul["summary"], sep="\t").seed[0] == row.perm_seed
    co = {k: f"{d}/call/{v}" for k, v in dict(edges="called_edges.tsv.gz", pagerank="pagerank.tsv", summary="summary.tsv",
                                               paths="paths.tsv.gz", block="block_null.tsv", block_edges="block_edges.tsv.gz",
                                               pairs_q="pairs_q.tsv.gz").items()}
    spec = dict(source="group", kind="sample", pcor_col="pcor_S1", p_col="p_nonnull_S1", p_raw_col="p_nonnull_S1", members=[], floor=False,
                summary_network="S1")
    rc, log = run_r_rule("call_network.R", f"{d}/tmp", "cleo_call_network",
                         dict(null=nul["null"], null_summary=nul["summary"], edges=net["edges"], summary=net["summary"], features=sf,
                              prior=pe, strength=ch["strength"]), co,
                         dict(block_null=False, max_paths=1000, spec=spec, mode="perm_noprior", threshold=0.15, consensus_min_samples="all",
                              lfdr_cut=0.5, safety_margin=0.9, damping=0.85),
                         dict(group="A", prior="real", call="perm0.15", network="ridge_S1"))
    assert rc == 0, log
    cs = pd.read_csv(co["summary"], sep="\t").iloc[0]
    assert np.isfinite(row.edge_cut_perm)
    assert abs(cs.cutoff_abs_pcor - row.edge_cut_perm) < 1e-12 and cs.n_above_cutoff == row.perm_n_above


def test_group_samples_must_list_the_sample(syn, tmp_path):
    rc, log, _ = calibrate(syn, str(tmp_path), group_samples=["S2"])
    assert rc != 0 and "[CLEO-E517]" in log and "group_samples" in log
