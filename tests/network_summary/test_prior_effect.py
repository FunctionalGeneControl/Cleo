"""Prior effect per sample (module 12 ns_prior_effect_sample, paired metacell bootstrap; final-boot).

The module 05 inputs are made by the REAL module 05 scripts (prepare_real_prior, choose_prior_strength, tune_ridge,
build_sample_network, build_network, call_network) on synthetic metacells, so the refit check against module 05
(E560) is a real check. Group A = 2 samples (single_<s> networks), group B = 1 sample (ridge_<s>), group F = 1 sample
with a feature detected in ONE metacell (most resamples lose it -> > 10 % failed refits, E559).
Checks: an independent re-implementation in plain rags2ridges (pcor, delta, SE, CI, v) and a single-arm bootstrap with
the same seed (= v_real: the resamples are shared); a hand-checked null case (both arms the same fit: every delta, CI
and v difference is exactly 0); summary counts recounted from the edge table; the called flags = module 05's called
networks; determinism (byte-identical reruns); the labelled row when module 05's network stopped (E510); E559; E560."""
import gzip
import os
import shutil
import subprocess

import numpy as np
import pandas as pd
import pytest
import yaml

from ns_helpers import read_table, run_ns_rule
from cleo_helpers import RSCRIPT, run_r_rule, spec_of, write_parquet

FEATS = ["TF1", "TF2", "TF3", "GA", "GB", "GC", "GD", "chr1_101_600", "chr1_2001_2500", "chr2_11_510"]
TYPES = ["TF"] * 3 + ["HVG"] * 4 + ["Enhancer"] * 3
GROUPS = {"A": ["A1", "A2"], "B": ["B1"], "F": ["F1"]}
SAMPLES = sorted(s for v in GROUPS.values() for s in v)
CALLS = [("fdr0.15", "global_fdr", 0.15), ("p0.5", "local_p", 0.5)]
NB = 40


def seed_of(s):
    return 42 + SAMPLES.index(s)


def net_of(g, s):
    return f"ridge_{s}" if len(GROUPS[g]) == 1 else f"single_{s}"


def simulate(d):
    rng = np.random.default_rng(7)
    p = len(FEATS)
    om = np.eye(p)
    for i, j in [(0, 3), (0, 7), (1, 4), (2, 5), (3, 7), (4, 8), (5, 9), (1, 6)]:
        om[i, j] = om[j, i] = 0.35
    cov = np.linalg.inv(om)
    files = {}
    for s in SAMPLES:
        y = rng.multivariate_normal(np.zeros(p), cov, size=60)
        if s == "F1":                      # GD detected in ONE metacell only
            y[:, 6] = 0.0
            y[5, 6] = 1.0
        y = (y - y.mean(0)) / y.std(0, ddof=1)
        df = pd.DataFrame(y, columns=FEATS)
        df.insert(0, "metacell", [f"{s}_mc{i}" for i in range(60)])
        files[s] = os.path.join(d, f"{s}.feature_matrix.parquet")
        write_parquet(df, files[s])
    pd.DataFrame({"feature": FEATS, "type": TYPES}).to_csv(os.path.join(d, "selected_features.tsv"), sep="\t", index=False)
    pr = pd.DataFrame([(FEATS[0], FEATS[3], "PCHi-C_high_confidence"), (FEATS[0], FEATS[7], "JASPAR2024_CORE"),
                       (FEATS[1], FEATS[4], "PCHi-C_high_confidence"), (FEATS[3], FEATS[7], "PCHi-C_high_confidence"),
                       (FEATS[5], FEATS[9], "JASPAR2024_CORE")], columns=["node_1", "node_2", "method"])
    pr.to_csv(os.path.join(d, "prior.tsv.gz"), sep="\t", index=False, compression="gzip")
    return files


def ok(rc_log):
    rc, log = rc_log
    assert rc == 0, log
    return log


@pytest.fixture(scope="module")
def world(tmp_path_factory):
    d = str(tmp_path_factory.mktemp("pe"))
    mats = simulate(d)
    R = os.path.join(d, "results", "05_cleo"); T = os.path.join(d, "tmp")
    sf = os.path.join(d, "selected_features.tsv")
    pe = {a: os.path.join(R, f"global/prior/{a}/prior_edges.tsv") for a in ("real", "identity")}
    ok(run_r_rule("prepare_real_prior.R", T, "cleo_prepare_real_prior", dict(prior=os.path.join(d, "prior.tsv.gz"), features=sf), [pe["real"]], {}))
    os.makedirs(os.path.dirname(pe["identity"]), exist_ok=True)
    open(pe["identity"], "w").write("node_1\tnode_2\tsources\tn_sources\n")       # = rule cleo_make_noprior_marker
    for g, smps in GROUPS.items():
        for arm in ("real", "identity"):
            G = os.path.join(R, "group", g, arm)
            st = os.path.join(G, "calibration/prior_strength.yaml")
            if arm == "real":          # calibration is unchanged module 05 code; a fixed safe a here (as tests/cleo/test_arms.py)
                os.makedirs(os.path.dirname(st), exist_ok=True)
                yaml.safe_dump(dict(group=g, prior="real", target_type="prior", a=0.02, b=0.98, choice_rule="best"), open(st, "w"))
            else:
                ok(run_r_rule("choose_prior_strength.R", T, "cleo_choose_prior_strength", dict(tables=[pe[arm]]),
                              dict(strength=st, summary=os.path.join(G, "calibration/calibration_summary.tsv")), dict(choice_rule="best"),
                              dict(group=g, prior=arm)))
            for s in smps:
                ok(run_r_rule("tune_ridge.R", T, "cleo_tune_ridge", dict(matrix=mats[s], prior=pe[arm], strength=st),
                              dict(lam=os.path.join(G, f"ridge/{s}.ridge.tsv"), folds=os.path.join(G, f"ridge/{s}.folds.tsv")),
                              dict(k_fold=5, lambda_grid=dict(min=0.01, max=1e4, n=15)), dict(group=g, prior=arm, sample=s)))
            if len(smps) == 1:
                ok(run_r_rule("build_network.R", T, "cleo_build_network",
                              dict(fit=[], matrices=[mats[smps[0]]], ridge=[os.path.join(G, f"ridge/{smps[0]}.ridge.tsv")], prior=pe[arm],
                                   strength=st, features=sf),
                              dict(edges=os.path.join(G, "network/edges.tsv.gz"), summary=os.path.join(G, "network/network_summary.tsv"),
                                   graph=os.path.join(G, "network/network.graphml")),
                              dict(p_cuts=[0.5, 0.9], samples=smps, consensus_min_samples="all"), dict(group=g, prior=arm)))
            else:
                for s in smps:
                    o = os.path.join(G, f"sample_network/{s}")
                    ok(run_r_rule("build_sample_network.R", T, "cleo_build_sample_network",
                                  dict(matrix=mats[s], ridge=os.path.join(G, f"ridge/{s}.ridge.tsv"), prior=pe[arm], strength=st, features=sf),
                                  dict(edges=f"{o}/edges.tsv.gz", summary=f"{o}/network_summary.tsv", graph=f"{o}/network.graphml"),
                                  dict(p_cuts=[0.5, 0.9], group_samples=smps), dict(group=g, prior=arm, sample=s)))
            for s in smps:
                net = net_of(g, s)
                src, sp = spec_of(net, smps)
                D = os.path.join(G, "network") if src == "group" else os.path.join(G, "sample_network", src)
                for cid, mode, thr in CALLS:
                    O = os.path.join(G, "called", cid, net)
                    ok(run_r_rule("call_network.R", T, "cleo_call_network",
                                  dict(edges=f"{D}/edges.tsv.gz", summary=f"{D}/network_summary.tsv", features=sf, prior=pe[arm], strength=st),
                                  dict(edges=f"{O}/called_edges.tsv.gz", pagerank=f"{O}/pagerank.tsv", summary=f"{O}/summary.tsv"),
                                  dict(spec=sp, mode=mode, threshold=thr, consensus_min_samples="all", lfdr_cut=0.5, safety_margin=0.9,
                                       damping=0.85), dict(group=g, prior=arm, call=cid, network=net)))
    return dict(d=d, R=R, T=T, sf=sf, pe=pe, mats=mats)


def m05_table(w, g, arm, s):
    """(module 05 all-pairs table, its pcor column) = rules/12_network_summary.smk ns_pe_m05()"""
    if len(GROUPS[g]) == 1:
        return os.path.join(w["R"], "group", g, arm, "network/edges.tsv.gz"), f"pcor_{s}"
    return os.path.join(w["R"], "group", g, arm, f"sample_network/{s}/edges.tsv.gz"), "pcor"


def pe_inputs(w, g, s, swap_real_to_identity=False):
    """= rules/12_network_summary.smk ns_pe_inputs() (every arm ok)"""
    ins = dict(matrix=w["mats"][s], features=w["sf"], prior_real=w["pe"]["real"], prior_identity=w["pe"]["identity"])
    for arm in ("real", "identity"):
        src = "identity" if (swap_real_to_identity and arm == "real") else arm
        G = os.path.join(w["R"], "group", g, src)
        ins[f"ridge_{arm}"] = os.path.join(G, f"ridge/{s}.ridge.tsv")
        ins[f"strength_{arm}"] = os.path.join(G, "calibration/prior_strength.yaml")
        ins[f"m05_edges_{arm}"] = m05_table(w, g, src, s)[0]
        ins[f"called_{arm}"] = [os.path.join(G, "called", c, net_of(g, s), "called_edges.tsv.gz") for c, _, _ in CALLS]
    if swap_real_to_identity:
        ins["prior_real"] = w["pe"]["identity"]
    return ins


def run_pe(w, g, s, out, ins=None, status=None, n_boot=NB):
    o = dict(edges=os.path.join(out, "edges.tsv.gz"), summary=os.path.join(out, "summary.tsv"))
    rc, log = run_ns_rule("prior_effect_sample.R", os.path.join(w["d"], "tmp_ns"), "ns_prior_effect_sample",
                          ins or pe_inputs(w, g, s), o,
                          dict(network_set="cleo", n_boot=n_boot, seed=seed_of(s), group_samples=GROUPS[g], calls=[c for c, _, _ in CALLS],
                               m05_network=net_of(g, s), m05_pcor_col=m05_table(w, g, "real", s)[1],
                               consistency_tol=1e-8),
                          dict(group=g, sample=s))
    return rc, log, o


@pytest.fixture(scope="module")
def a1(world):
    rc, log, o = run_pe(world, "A", "A1", os.path.join(world["d"], "ns", "A", "A1"))
    assert rc == 0, log
    return dict(log=log, edges=read_table(o["edges"], sep="\t"), summary=read_table(o["summary"], sep="\t"), out=o)


INDEP = r'''
suppressPackageStartupMessages({ library(rags2ridges); library(data.table) })
a <- commandArgs(TRUE); Y <- as.data.frame(arrow::read_parquet(a[1])); Y <- as.matrix(Y[, -1]); p <- ncol(Y)
pr <- fread(a[2]); A <- matrix(0, p, p, dimnames = list(colnames(Y), colnames(Y)))
for (i in seq_len(nrow(pr))) { A[pr$node_1[i], pr$node_2[i]] <- 1; A[pr$node_2[i], pr$node_1[i]] <- 1 }
st <- yaml::read_yaml(a[3]); aa <- as.numeric(st$a)
Qr <- aa * (diag(rowSums(A)) - A) + (1 - aa) * diag(p); Qi <- diag(p)
lr <- fread(a[4])$lambda_min[1]; li <- fread(a[5])$lambda_min[1]; nb <- as.integer(a[6]); seed <- as.integer(a[7])
ut <- upper.tri(diag(p))
pc <- function(Yx, lam, Q) { P <- ridgeP(covML(Yx), lambda = lam, target = Q, type = "Alt"); m <- -cov2cor(P); m[ut] }
z <- function(x) atanh(pmin(pmax(x, -0.999999), 0.999999))
# (1) the paired bootstrap, written independently
set.seed(seed); D <- NULL; VR <- NULL; VI <- NULL
for (b in seq_len(nb)) { Yb <- scale(Y[sample.int(nrow(Y), replace = TRUE), ]); r <- z(pc(Yb, lr, Qr)); i <- z(pc(Yb, li, Qi))
  D <- rbind(D, tanh(r) - tanh(i)); VR <- rbind(VR, r); VI <- rbind(VI, i) }
# (2) a SINGLE-ARM bootstrap of the real arm alone with the same seed (module 11 bootstrap_sample_network.R design)
set.seed(seed); Z1 <- NULL
for (b in seq_len(nb)) { Yb <- scale(Y[sample.int(nrow(Y), replace = TRUE), ]); Z1 <- rbind(Z1, z(pc(Yb, lr, Qr))) }
out <- data.table(pcor_real = pc(Y, lr, Qr), pcor_identity = pc(Y, li, Qi), ci_lo = apply(D, 2, quantile, 0.025, names = FALSE),
                  ci_hi = apply(D, 2, quantile, 0.975, names = FALSE), v_real = apply(VR, 2, var), v_identity = apply(VI, 2, var),
                  se_delta_z = apply(VR - VI, 2, sd), v_single_arm = apply(Z1, 2, var))
fwrite(out, a[8], sep = "\t")
'''


def test_matches_an_independent_paired_bootstrap_and_a_single_arm_bootstrap(world, a1, tmp_path):
    G = os.path.join(world["R"], "group", "A")
    scr = tmp_path / "indep.R"; scr.write_text(INDEP)
    res = tmp_path / "indep.tsv"
    p = subprocess.run([RSCRIPT, str(scr), world["mats"]["A1"], world["pe"]["real"], f"{G}/real/calibration/prior_strength.yaml",
                        f"{G}/real/ridge/A1.ridge.tsv", f"{G}/identity/ridge/A1.ridge.tsv", str(NB), str(seed_of("A1")), str(res)],
                       capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    ind = pd.read_csv(res, sep="\t")
    e = a1["edges"][a1["edges"].call == "fdr0.15"].reset_index(drop=True)
    assert len(e) == 45 and (e.n_boot_ok == NB).all()
    for c in ("pcor_real", "pcor_identity", "ci_lo", "ci_hi", "v_real", "v_identity", "se_delta_z"):
        np.testing.assert_allclose(e[c].values, ind[c].values, rtol=1e-9, atol=1e-12, err_msg=c)
    np.testing.assert_allclose(e.delta_pcor.values, ind.pcor_real.values - ind.pcor_identity.values, atol=1e-12)
    # SAME RESAMPLES in both arms: v_real = the single-arm bootstrap of the real arm with the same seed
    np.testing.assert_allclose(e.v_real.values, ind.v_single_arm.values, rtol=1e-12, atol=0)
    assert (e.ci_excludes_0 == ((e.ci_lo > 0) | (e.ci_hi < 0))).all()
    assert e.ci_excludes_0.any() and not e.ci_excludes_0.all()            # informative on this world


def test_full_fit_is_module05_and_called_flags_are_module05s(world, a1):
    e = a1["edges"]
    n_called = []
    for arm in ("real", "identity"):
        t = read_table(m05_table(world, "A", arm, "A1")[0], sep="\t")
        x = e[e.call == "fdr0.15"].reset_index(drop=True)
        assert list(zip(x.node_1, x.node_2)) == list(zip(t.node_1, t.node_2))           # module 05's pair order
        np.testing.assert_allclose(x[f"pcor_{arm}"].values, t.pcor.values, atol=1e-12)
        for cid, _, _ in CALLS:
            ce = read_table(os.path.join(world["R"], "group", "A", arm, "called", cid, "single_A1", "called_edges.tsv.gz"), sep="\t")
            keys = {tuple(sorted(k)) for k in zip(ce.node_1, ce.node_2)}
            strict = {tuple(sorted(k)) for k, s in zip(zip(ce.node_1, ce.node_2), ce["strict_called"] if "strict_called" in ce else ce.strict) if s}
            y = e[e.call == cid]
            got = {tuple(sorted(k)) for k, c in zip(zip(y.node_1, y.node_2), y[f"called_{arm}"]) if c}
            got_s = {tuple(sorted(k)) for k, c in zip(zip(y.node_1, y.node_2), y[f"strict_called_{arm}"]) if c}
            assert got == keys and got_s == strict, (arm, cid)
            n_called.append(len(keys))
    assert sum(n_called) > 0 and 0 in n_called          # informative, and an EMPTY called network (W512 form) is read too
    s = a1["summary"]
    assert (s.max_abs_dz_module05_real <= 1e-8).all() and (s.max_abs_dz_module05_identity <= 1e-8).all()
    assert "CHECK [real]" in a1["log"] and "-> OK" in a1["log"]


def test_summary_counts_recounted_from_the_edge_table(world, a1):
    e, s = a1["edges"], a1["summary"]
    assert set(s.status) == {"ok"} and (s.seed == seed_of("A1")).all() and (s.n_boot == NB).all() and (s.n_boot_failed == 0).all()
    assert f"seed {seed_of('A1')}" in a1["log"]
    base = e[e.call == "fdr0.15"]
    assert len(s) == 3 * 11 * (1 + len(CALLS))     # prior_pair x (all, strict, 6 types, 3 classes) x (all pairs + each call)
    for _, r in s.iterrows():
        x = base if r.pair_set == "all_pairs" else e[(e.call == r.call) & (e.called_real | e.called_identity)]
        if r.prior_pair != "all":
            x = x[x.prior_pair == (r.prior_pair == "prior")]
        if r.edge_type == "strict":
            x = x[x.strict_type]
        elif r.edge_type in ("direct_regulatory", "indirect_regulatory", "conditional_coaccessibility"):
            x = x[x.edge_class == r.edge_type]
        elif r.edge_type != "all":
            x = x[x.edge_type == r.edge_type]
        assert r.pairs == len(x) and r.ci_excludes_0 == x.ci_excludes_0.sum(), (r.pair_set, r.call, r.prior_pair, r.edge_type)
        assert r.ci_excludes_0_up == (x.ci_excludes_0 & (x.ci_lo > 0)).sum() and r.ci_excludes_0_down == (x.ci_excludes_0 & (x.ci_hi < 0)).sum()
        if len(x):
            assert np.isclose(r.median_abs_delta, np.median(np.abs(x.delta_pcor))) and np.isclose(r.max_abs_delta, np.abs(x.delta_pcor).max())
    allr = s[(s.pair_set == "all_pairs") & (s.prior_pair == "all") & (s.edge_type == "all")].iloc[0]
    assert allr.pairs == 45 and pd.isna(allr.call)
    # hand count of the pair types: 3 TFs, 4 genes, 3 enhancers -> enh-TF 9, enh-gene 12, enh-enh 3, TF-gene 12,
    # gene-gene 6, TF-TF 3; classes direct 21, indirect 21, co-accessibility 3; 5 prior pairs
    by = s[(s.pair_set == "all_pairs") & (s.prior_pair == "all")].set_index("edge_type").pairs
    assert [by[k] for k in ("enh-TF", "enh-gene", "enh-enh", "TF-gene", "gene-gene", "TF-TF", "strict")] == [9, 12, 3, 12, 6, 3, 21]
    assert [by[k] for k in ("direct_regulatory", "indirect_regulatory", "conditional_coaccessibility")] == [21, 21, 3]
    assert s[(s.pair_set == "all_pairs") & (s.prior_pair == "prior") & (s.edge_type == "all")].pairs.iloc[0] == 5


def test_hand_checked_null_case_both_arms_the_same_fit(world, tmp_path):
    """real := the identity arm's own fit (ridge, strength, prior): every delta, CI bound and v difference is exactly 0,
    no CI excludes 0, and the counts are known by hand (45 pairs, 0 excluding 0, median |delta| 0)."""
    ins = pe_inputs(world, "A", "A2", swap_real_to_identity=True)
    rc, log, o = run_pe(world, "A", "A2", str(tmp_path / "null"), ins=ins)
    assert rc == 0, log
    e = read_table(o["edges"], sep="\t"); s = read_table(o["summary"], sep="\t")
    assert (e.delta_pcor == 0).all() and (e.ci_lo == 0).all() and (e.ci_hi == 0).all() and (e.se_delta_z == 0).all()
    assert (e.v_real == e.v_identity).all() and not e.ci_excludes_0.any() and (e.called_real == e.called_identity).all()
    r = s[(s.pair_set == "all_pairs") & (s.prior_pair == "all") & (s.edge_type == "all")].iloc[0]
    assert (r.pairs, r.ci_excludes_0, r.median_abs_delta, r.max_abs_delta) == (45, 0, 0, 0)


def test_one_sample_group_uses_its_ridge_network(world, tmp_path):
    rc, log, o = run_pe(world, "B", "B1", str(tmp_path / "B1"))
    assert rc == 0, log
    s = read_table(o["summary"], sep="\t")
    assert set(s.m05_network) == {"ridge_B1"} and (s.max_abs_dz_module05_real <= 1e-8).all() and (s.seed == seed_of("B1")).all()


def _bytes(path):
    return gzip.open(path, "rb").read() if path.endswith(".gz") else open(path, "rb").read()


def test_deterministic_reruns_are_byte_identical(world, a1, tmp_path):
    rc, log, o = run_pe(world, "A", "A1", str(tmp_path / "again"))
    assert rc == 0, log
    for k in ("edges", "summary"):
        assert _bytes(o[k]) == _bytes(a1["out"][k]), k


def test_not_built_network_gives_a_labelled_row(world, tmp_path):
    """module 05's single-sample network of an arm was NOT BUILT (CLEO-W561 stub: the prior floor
    failed) -> the stub is an ordinary input, the script detects it: no refit, a labelled row (status
    not_built_prior_floor + the stub's reason), edges written empty with the reason; the collector keeps the row."""
    from ns_helpers import write_stub, STUB_LINE
    ins = pe_inputs(world, "A", "A2")
    line = STUB_LINE.format(s="A2", a="real", g="A")
    st = str(tmp_path / "stub")
    m5 = os.path.join(st, "sample_network", "A2", "edges.tsv.gz")
    write_stub(m5, ["node_1", "node_2", "type_1", "type_2", "prior", "pcor", "p_nonnull", "in_network"], line)
    called = []
    for c, _, _ in CALLS:
        f = os.path.join(st, "called", c, net_of("A", "A2"), "called_edges.tsv.gz")
        write_stub(f, ["network", "node_1", "node_2", "type_1", "type_2", "edge_type", "strict", "strict_called", "prior", "pcor",
                       "p_nonnull", "lfdr", "qval"], line)
        called.append(f)
    ins["m05_edges_real"] = m5; ins["called_real"] = called
    rc, log, o = run_pe(world, "A", "A2", str(tmp_path / "stopped"), ins=ins)
    assert rc == 0, log
    s = read_table(o["summary"], sep="\t")
    assert len(s) == 1 and s.status.iloc[0] == "not_built_prior_floor" and "W561" in s.note.iloc[0] and "real arm" in s.note.iloc[0]
    assert "0.0400" in s.note.iloc[0] and "NOT BUILT" in s.note.iloc[0]
    assert pd.isna(s.pairs.iloc[0]) and s.seed.iloc[0] == seed_of("A2") and s.n_boot.iloc[0] == NB
    first = gzip.open(o["edges"], "rt").readline()
    assert first.startswith("# CLEO: this step ran; 0 rows passed") and "NOT BUILT" in first and "W561" in first
    assert len(read_table(o["edges"], sep="\t")) == 0
    assert "### CLEO WARNING W561" in log
    # a stub network with a NON-stub call is inconsistent: E561, never read as empty
    ins2 = dict(ins); ins2["called_real"] = pe_inputs(world, "A", "A2")["called_real"]
    rc2, log2, _ = run_pe(world, "A", "A2", str(tmp_path / "bad"), ins=ins2)
    assert rc2 != 0 and "CLEO-E561" in log2
    # the collector keeps the labelled row next to a computed sample
    out = str(tmp_path / "all.tsv")
    rc, log2 = run_ns_rule("collect_prior_effect.R", os.path.join(world["d"], "tmp_ns"), "ns_collect_prior_effect",
                           [os.path.join(world["d"], "ns", "A", "A1", "summary.tsv"), o["summary"]], [out], {})
    assert rc == 0, log2
    c = pd.read_csv(out, sep="\t")
    assert set(c["sample"]) == {"A1", "A2"} and c[c["sample"] == "A2"].status.tolist() == ["not_built_prior_floor"]
    assert "samples not computed (single-sample network NOT BUILT, labelled rows): 1" in log2


def test_rough_bootstrap_p_and_q(world, a1):
    """F6 (b): p_boot = 2 x min(share delta <= 0, share delta >= 0) bounded by 1 / (n_ok + 1) and 1; q_boot = BH over the
    sample's pairs (the same in every call); the summary counts are recounted from the edge table."""
    e = read_table(a1["out"]["edges"], sep="\t")
    assert {"p_boot", "q_boot"} <= set(e.columns)
    nb = NB
    assert (e.p_boot >= 1 / (nb + 1) - 1e-12).all() and (e.p_boot <= 1).all()
    c1 = e[e.call == e.call.iloc[0]].reset_index(drop=True)
    # BH by hand
    p = c1.p_boot.to_numpy(); n = len(p); o = p.argsort()[::-1]; q = [0.0] * n; prev = 1.0
    for rank, i in zip(range(n, 0, -1), o):
        prev = min(prev, p[i] * n / rank); q[i] = prev
    assert max(abs(a - b) for a, b in zip(q, c1.q_boot)) < 1e-9
    for c in e.call.unique():
        assert (e[e.call == c].q_boot.to_numpy() == c1.q_boot.to_numpy()).all()
    # a CI that excludes 0 (95 % percentile) has p <= ~0.05 (same resamples): consistency check
    ex = c1[c1.ci_excludes_0]
    assert (ex.p_boot <= 0.06).all()
    s = read_table(a1["out"]["summary"], sep="\t")
    r = s[(s.pair_set == "all_pairs") & (s.prior_pair == "all") & (s.edge_type == "all")].iloc[0]
    assert r["n_q_boot_le_0.05"] == (c1.q_boot <= 0.05).sum() and r["n_p_boot_le_0.05"] == (c1.p_boot <= 0.05).sum()
    assert r["n_q_boot_le_0.1"] == (c1.q_boot <= 0.1).sum()


def test_more_than_10pct_failed_refits_stops_with_e559(world, tmp_path):
    rc, log, o = run_pe(world, "F", "F1", str(tmp_path / "F1"))
    assert rc != 0 and "[CLEO-E559]" in log and "F1" in log, log[-2000:]
    assert "paired bootstrap refits failed" in log
    assert not os.path.exists(o["summary"])


def test_refit_differing_from_module05_stops_with_e560(world, tmp_path):
    src, col = m05_table(world, "A", "identity", "A1")
    t = read_table(src, sep="\t")
    t.loc[3, col] += 0.01
    bad = str(tmp_path / "edges.tsv.gz")
    t.to_csv(bad, sep="\t", index=False, compression="gzip")
    ins = pe_inputs(world, "A", "A1"); ins["m05_edges_identity"] = bad
    rc, log, _ = run_pe(world, "A", "A1", str(tmp_path / "bad"), ins=ins)
    assert rc != 0 and "[CLEO-E560]" in log and "identity" in log
