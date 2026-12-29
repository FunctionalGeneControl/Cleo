"""Network CALLING: workflow/scripts/05_cleo/call_network.R + call_lib.R, consensus_k (cleo_common.R)
and the grouping label check (grouping.py). SYNTHETIC data only, seed 42.

The fused fit is made by hand, as in test_prior_floor.py: 3 samples, 250 features (25 TF, 100 HVG, 125 Enhancer),
precision matrices written directly, so every partial correlation is known and nothing is fitted. 5 % of the pairs carry
a shared signal (normal, sd 0.05: a continuous tail overlapping the null, the shape of the real T2D / monocyte / Skin
networks, which have 245-250 features too), the 30 strongest of them with the sign FLIPPED in sample S3 (consensus sign tests); noise = a component
shared by the samples (sd 0.028: fused donors are pulled together) + per-sample noise (sd 0.012). With independent
per-sample noise the AVERAGE's signal separates sharply from its null and fdrtool's q-value and lfdr disagree
(test_sharp_separation_q_and_lfdr_disagree). The REAL
build_network.R makes edges.tsv.gz / network_summary.tsv from it; the calling step then reads only those files.
Single-sample networks: an edges.tsv.gz in cleo_build_sample_network's format, P(non-null) from cleo_common.R's
p_nonnull() on a known pcor vector. Every expected answer is computed independently here (fdrtool called directly in R,
the mean-lfdr call rule, consensus / strict rules / majority in Python, PageRank with python-igraph).
global_fdr call rule (mean lfdr): among pairs with P(non-null) > lfdr_cut, sorted by lfdr (ties:
|pcor| desc, then node_1, node_2), the LARGEST prefix whose mean lfdr <= network_fdr (Sun & Cai 2007; Efron 2007)."""
import os
import re
import subprocess

import numpy as np
import pandas as pd
import pytest
import yaml

from cleo_helpers import RSCRIPT, REPO, SCRIPTS, read_table, run_r_rule

SMPS = ["S1", "S2", "S3"]
P = 250
FEATS = [f"TF{i:02d}" for i in range(25)] + [f"G{i:03d}" for i in range(100)] + [f"chr1_{1000 * i + 1}_{1000 * i + 500}" for i in range(125)]
TYPES = ["TF"] * 25 + ["HVG"] * 100 + ["Enhancer"] * 125
FTYPE = dict(zip(FEATS, TYPES))
CUTS = [0.5, 0.9]
FDR = 0.15
LFDR_CUT, MARGIN, DAMP = 0.5, 0.9, 0.85
BASE_BUILD = "e00e794"     # build_network.R before the consensus_k refactor (release-prep head this branch starts from)
BASE_CALL = "2a9a12b"      # call_network.R / call_lib.R before the mean-lfdr rule (q-value rule): local_p must be unchanged


def tsv(path):
    return read_table(path)          # the pipeline's reader: skips the "# CLEO: this step ran; 0 rows passed" line


MEMBER_COLS = ["member_realised_fdr", "member_realised_fdr_mean", "member_realised_fdr_strict", "member_realised_fdr_strict_mean",
               "consensus_kth_member_lfdr_mean", "consensus_kth_member_lfdr_mean_strict"]


def parse_members(s):
    return {k: float(v) for k, v in (x.split(":") for x in s.split(";"))}


def key(a, b):
    return [f"{min(x, y)}|{max(x, y)}" for x, y in zip(a, b)]


def strength(path, a):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    yaml.safe_dump(dict(group="A", prior="real", target_type="prior", a=float(a), b=float(1 - a), choice_rule="best"), open(path, "w"))
    return path


def build(d, tag, a=0.0, k="all", src=None):
    O = os.path.join(d, tag)
    st = strength(os.path.join(O, "prior_strength.yaml"), a)
    rc, log = run_r_rule("build_network.R", os.path.join(d, "tmp"), "cleo_build_network",
                         dict(fit=[os.path.join(d, "fusion_fit.rds")], matrices=[], ridge=[], prior=os.path.join(d, "prior_edges.tsv"),
                              strength=st, features=os.path.join(d, "features.tsv")),
                         dict(edges=os.path.join(O, "edges.tsv.gz"), summary=os.path.join(O, "network_summary.tsv"),
                              graph=os.path.join(O, "network.graphml")),
                         dict(p_cuts=CUTS, samples=SMPS, consensus_min_samples=k), dict(group="A", prior="real"), src=src)
    return rc, log, O


@pytest.fixture(scope="module")
def syn(tmp_path_factory):
    d = str(tmp_path_factory.mktemp("calling"))
    rng = np.random.default_rng(42)
    iu = np.triu_indices(P, 1)
    n = len(iu[0])
    sig = rng.choice(n, n // 20, replace=False)
    base = np.zeros(n)
    base[sig] = rng.normal(0, 0.05, len(sig))
    flip = sig[np.argsort(-np.abs(base[sig]))[:30]]
    shared = rng.normal(0, 0.028, n)      # fused donors share most of their noise (fusion pulls them together)
    W = {}
    for s in SMPS:
        w = base + shared + rng.normal(0, 0.012, n)
        if s == "S3":
            w[flip] = -w[flip]
        W[s] = w
        m = np.eye(P)
        m[iu] = -w
        m[(iu[1], iu[0])] = -w            # to_pcor(P) = -cov2cor(P): off-diagonal pcor = w exactly
        pd.DataFrame(m).to_csv(os.path.join(d, f"{s}.P.tsv"), sep="\t", index=False, header=False)
    feats_r = "c(" + ", ".join(repr(f) for f in FEATS) + ")"
    code = (f'smps <- c({", ".join(repr(s) for s in SMPS)}); feats <- {feats_r}; '
            f'Pl <- setNames(lapply(smps, function(s) {{ m <- as.matrix(read.table(file.path("{d}", paste0(s, ".P.tsv")))); '
            f'dimnames(m) <- list(feats, feats); m }}), smps); '
            f'saveRDS(list(samples = smps, features = feats, Plist = Pl), file.path("{d}", "fusion_fit.rds"))')
    r = subprocess.run([RSCRIPT, "-e", code], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    pd.DataFrame({"feature": FEATS, "type": TYPES}).to_csv(os.path.join(d, "features.tsv"), sep="\t", index=False)
    prior = [(FEATS[iu[0][k]], FEATS[iu[1][k]]) for k in sig[30:60]]
    pd.DataFrame(prior, columns=["node_1", "node_2"]).to_csv(os.path.join(d, "prior_edges.tsv"), sep="\t", index=False)
    rc, log, O = build(d, "net")
    assert rc == 0, log
    # single-sample network of S1 in cleo_build_sample_network's format (pcor = S1's + extra noise; P from p_nonnull())
    ws = W["S1"] + rng.normal(0, 0.01, n)
    pd.DataFrame({"pcor": ws}).to_csv(os.path.join(d, "single_w.tsv"), sep="\t", index=False)
    sn = os.path.join(d, "single", "S1")
    os.makedirs(sn)
    src = f"""
source(file.path(snakemake@scriptdir, "cleo_common.R"))
w <- fread("{d}/single_w.tsv")$pcor; feats <- {feats_r}
ft <- fread("{d}/features.tsv"); ty <- setNames(ft$type, ft$feature)
ut <- upper.tri(diag({P})); idx <- which(ut, arr.ind = TRUE); ln <- p_nonnull(w)
A <- read_prior_adjacency("{d}/prior_edges.tsv", feats)
e <- data.table(node_1 = feats[idx[, 1]], node_2 = feats[idx[, 2]], type_1 = ty[feats[idx[, 1]]], type_2 = ty[feats[idx[, 2]]],
                prior = A[ut] > 0, pcor = w, p_nonnull = ln$p, in_network = ln$p > 0.9)
fwrite(e, "{sn}/edges.tsv.gz", sep = "\\t")
fwrite(rbindlist(lapply(c(0.5, 0.9), function(cc) data.table(network = "S1", cut = cc, mode = "single_sample", edges = sum(ln$p > cc)))),
       "{sn}/network_summary.tsv", sep = "\\t")
"""
    rc, log = run_r_rule("x", os.path.join(d, "tmp"), "make_single", {}, [os.path.join(sn, "x")], {}, src=src)
    assert rc == 0, log
    return dict(d=d, net=O, single=sn, W=W, flip=set(key([FEATS[iu[0][k]] for k in flip], [FEATS[iu[1][k]] for k in flip])))


SPEC = {
    "fused": lambda s: dict(kind="sample", pcor_col=f"pcor_{s}", p_col=f"p_nonnull_{s}", p_raw_col=f"p_nonnull_{s}", members=[],
                            floor=False, summary_network=s),
    "average": dict(kind="average", pcor_col="pcor_average", p_col="p_nonnull_average", p_raw_col="p_nonnull_average_raw",
                    members=SMPS, floor=True, summary_network="average"),
    "consensus": dict(kind="consensus", pcor_col="pcor_average", p_col="p_nonnull_consensus", p_raw_col="p_nonnull_consensus_raw",
                      members=SMPS, floor=True, summary_network="consensus"),
    "single": dict(kind="sample", pcor_col="pcor", p_col="p_nonnull", p_raw_col="p_nonnull", members=[], floor=False, summary_network="S1"),
}


def call(syn, network, spec, mode="global_fdr", thr=FDR, k="all", a=0.0, tag=None, edges=None, summary=None, features=None,
         lfdr_cut=LFDR_CUT, net_dir=None):
    tag = tag or f"{network}_{mode}_{thr}_{k}_{a}"
    O = os.path.join(syn["d"], "called", tag)
    src_dir = syn["single"] if network.startswith("single") else (net_dir or syn["net"])
    st = strength(os.path.join(O, "prior_strength.yaml"), a)
    rc, log = run_r_rule("call_network.R", os.path.join(syn["d"], "tmp"), "cleo_call_network",
                         dict(edges=edges or os.path.join(src_dir, "edges.tsv.gz"),
                              summary=summary or os.path.join(src_dir, "network_summary.tsv"),
                              features=features or os.path.join(syn["d"], "features.tsv"),
                              prior=os.path.join(syn["d"], "prior_edges.tsv"), strength=st),
                         dict(edges=os.path.join(O, "called_edges.tsv.gz"), pagerank=os.path.join(O, "pagerank.tsv"),
                              summary=os.path.join(O, "summary.tsv")),
                         dict(spec=spec, mode=mode, threshold=thr, consensus_min_samples=k, lfdr_cut=lfdr_cut,
                              safety_margin=MARGIN, damping=DAMP),
                         dict(group="A", prior="real", call=f"{'fdr' if mode == 'global_fdr' else 'p'}{thr}", network=network))
    return rc, log, O


def fdrtool_direct(d, w):
    """lfdr and qval of fdrtool called directly (independent of call_lib.R)."""
    f = os.path.join(d, f"w_{abs(hash(tuple(np.round(w[:5], 12))))}.tsv")
    pd.DataFrame({"w": w}).to_csv(f, sep="\t", index=False)
    out = f + ".fd.tsv"
    code = (f'suppressPackageStartupMessages(library(fdrtool)); w <- read.delim("{f}")$w; '
            f'fd <- fdrtool(w, statistic = "correlation", plot = FALSE, verbose = FALSE); '
            f'write.table(data.frame(lfdr = fd$lfdr, qval = fd$qval), "{out}", sep = "\\t", row.names = FALSE, quote = FALSE)')
    r = subprocess.run([RSCRIPT, "-e", code], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return pd.read_csv(out, sep="\t")


def mean_lfdr_rule(lfdr, w, n1, n2, fdr=FDR, cut=LFDR_CUT):
    """The mean-lfdr rule written independently in Python: boolean mask of the called pairs."""
    lfdr, w = np.asarray(lfdr), np.asarray(w)
    elig = [i for i in range(len(lfdr)) if 1 - lfdr[i] > cut]
    elig.sort(key=lambda i: (lfdr[i], -abs(w[i]), n1[i], n2[i]))
    k, tot = 0, 0.0
    for j, i in enumerate(elig, 1):
        tot += lfdr[i]
        if tot / j <= fdr:
            k = j
    m = np.zeros(len(lfdr), bool)
    m[elig[:k]] = True
    return m


def lib_eval(syn, body, tag):
    """Run R code with cleo_common.R + call_lib.R sourced (mock snakemake object); returns (rc, output)."""
    src = ('source(file.path(snakemake@scriptdir, "cleo_common.R")); source(file.path(snakemake@scriptdir, "call_lib.R"))\n' + body)
    return run_r_rule("x", os.path.join(syn["d"], "tmp"), f"lib_{tag}", {}, [os.path.join(syn["d"], "lib", tag)], {}, src=src)


# ── 1. the global_fdr selection = the mean-lfdr rule on fdrtool's lfdr ────────────────────────────────────────────
@pytest.mark.parametrize("net", ["fused_S1", "fused_S3", "average", "single_S1"])
def test_selection_is_the_mean_lfdr_rule(syn, net):
    spec = SPEC["fused"](net.split("_")[1]) if net.startswith("fused") else SPEC[net.split("_")[0]]
    rc, log, O = call(syn, net, spec)
    assert rc == 0, log
    src = os.path.join(syn["single"] if net.startswith("single") else syn["net"], "edges.tsv.gz")
    e = tsv(src)
    w = e[spec["pcor_col"]].values
    fd = fdrtool_direct(syn["d"], w)
    sel = mean_lfdr_rule(fd.lfdr.values, w, e.node_1.tolist(), e.node_2.tolist())
    want = set(np.array(key(e.node_1, e.node_2))[sel])
    got = tsv(os.path.join(O, "called_edges.tsv.gz"))
    assert set(key(got.node_1, got.node_2)) == want and len(want) > 50
    m = pd.Series(range(len(e)), index=key(e.node_1, e.node_2))[key(got.node_1, got.node_2)].values
    assert np.allclose(got.qval, fd.qval.values[m], atol=1e-12) and np.allclose(got.lfdr, fd.lfdr.values[m], atol=1e-12)
    assert (got.lfdr < 1 - LFDR_CUT).all()                                   # subset of the calibrated P > 0.5 network
    sm = tsv(os.path.join(O, "summary.tsv")).iloc[0]
    assert sm.n_called == len(want) and sm.n_pairs == P * (P - 1) // 2 and sm.lfdr_basis == "network_fit"
    assert np.isclose(sm.realised_fdr, got.lfdr.mean()) and sm.realised_fdr <= FDR
    assert all(pd.isna(sm[c]) for c in MEMBER_COLS)                          # consensus-only columns: NA here
    assert np.isclose(sm.max_qval, got.qval.max())                           # reported, not used
    # largest: adding the next eligible pair would push the mean above network_fdr
    nxt = np.sort(fd.lfdr.values[(~sel) & (fd.lfdr.values < 1 - LFDR_CUT)])
    if len(nxt):
        assert (got.lfdr.sum() + nxt[0]) / (len(got) + 1) > FDR
    assert "REFIT" in log and "-> OK" in log and "estimated network FDR (mean lfdr)" in log


def test_mean_lfdr_rule_toy_known_answer(syn):
    # lfdr .01 .05 .10 .20 .30 .45 | .60 1 (not eligible: P <= 0.5). Running means .01 .03 .0533 .09 .132 .185 -> the
    # first 5 are called, realised FDR .132. Given in shuffled order: the answer must not depend on the input order.
    rc, out = lib_eval(syn, """
l <- c(.30, .60, .01, 1, .45, .10, .05, .20); w <- c(.3, .1, .9, 0, .2, .7, .8, .5)
r <- call_mean_lfdr(l, w, letters[1:8], LETTERS[1:8], 0.15, 0.5)
cat(sprintf("TOY keep=%s n_elig=%d realised=%.4f\\n", paste(which(r$keep), collapse = ","), r$n_eligible, r$realised))
r <- call_mean_lfdr(l, w, letters[1:8], LETTERS[1:8], 0.009, 0.5)
cat(sprintf("TOY0 n=%d realised=%s\\n", sum(r$keep), r$realised))
r <- call_mean_lfdr(c(.6, .7, 1), c(.1, .2, .3), c("a", "b", "c"), c("x", "y", "z"), 0.15, 0.5)
cat(sprintf("TOYNONE n=%d n_elig=%d realised=%s\\n", sum(r$keep), r$n_eligible, r$realised))
""", "toy")
    assert rc == 0, out
    assert "TOY keep=1,3,6,7,8 n_elig=6 realised=0.1320" in out          # .30 .01 .10 .05 .20
    assert "TOY0 n=0 realised=NA" in out                                 # .01 alone is above 0.009: nothing called
    assert "TOYNONE n=0 n_elig=0 realised=NA" in out


def test_mean_lfdr_rule_ties(syn):
    # lfdr .1 .1 .1 .25 .25 .25: running means .1 .1 .1 .1375 .16 -> 4 called = the three .1 + ONE of the .25 ties.
    # Tie-break 1: larger |pcor| wins (pair 5, |pcor| .4 > .2). Tie-break 2 (equal |pcor|): node_1, then node_2 by name.
    rc, out = lib_eval(syn, """
l <- c(.1, .1, .1, .25, .25, .25)
r <- call_mean_lfdr(l, c(.5, .5, .5, .2, -.4, .2), c("a", "b", "c", "d", "e", "f"), rep("z", 6), 0.15, 0.5)
cat("TIE1", paste(which(r$keep), collapse = ","), "\\n")
r <- call_mean_lfdr(l, c(.5, .5, .5, .2, .2, .2), c("a", "b", "c", "q", "p", "p"), c("z", "z", "z", "a", "y", "x"), 0.15, 0.5)
cat("TIE2", paste(which(r$keep), collapse = ","), "\\n")
""", "ties")
    assert rc == 0, out
    assert "TIE1 1,2,3,5" in out
    assert "TIE2 1,2,3,6" in out                                         # p|x before p|y before q|a
    py = mean_lfdr_rule([.1, .1, .1, .25, .25, .25], [.5, .5, .5, .2, .2, .2], ["a", "b", "c", "q", "p", "p"], ["z", "z", "z", "a", "y", "x"])
    assert np.flatnonzero(py).tolist() == [0, 1, 2, 5]


def write_single(syn, d, rcode, tag):
    """A single-sample edge table in cleo_build_sample_network's format from R code that defines w (length P(P-1)/2)."""
    os.makedirs(d, exist_ok=True)
    src = f"""
source(file.path(snakemake@scriptdir, "cleo_common.R"))
feats <- c({", ".join(repr(f) for f in FEATS)}); n <- {P * (P - 1) // 2}
{rcode}
ft <- fread("{syn['d']}/features.tsv"); ty <- setNames(ft$type, ft$feature)
ut <- upper.tri(diag({P})); idx <- which(ut, arr.ind = TRUE); ln <- p_nonnull(w)
cat("P>0.5", sum(ln$p > 0.5), "\\n")
fwrite(data.table(node_1 = feats[idx[, 1]], node_2 = feats[idx[, 2]], type_1 = ty[feats[idx[, 1]]], type_2 = ty[feats[idx[, 2]]],
                  prior = FALSE, pcor = w, p_nonnull = ln$p, in_network = ln$p > 0.9), "{d}/edges.tsv.gz", sep = "\\t")
fwrite(data.table(network = "S1", cut = c(0.5, 0.9), mode = "single_sample", edges = c(sum(ln$p > 0.5), sum(ln$p > 0.9))),
       "{d}/network_summary.tsv", sep = "\\t")
"""
    rc, log = run_r_rule("x", os.path.join(syn["d"], "tmp"), f"make_{tag}", {}, [os.path.join(d, "x")], {}, src=src)
    assert rc == 0, log
    return os.path.join(d, "edges.tsv.gz"), os.path.join(d, "network_summary.tsv")


def test_empty_network_w512(syn):
    # pure null (no signal): fdrtool gives lfdr = 1 everywhere -> nothing eligible -> an EMPTY network, written, W512
    ed, su = write_single(syn, os.path.join(syn["d"], "null"), "set.seed(42); w <- rnorm(n, 0, 0.03)", "null")
    rc, log, O = call(syn, "single_S1", SPEC["single"], edges=ed, summary=su, tag="w512_empty")
    assert rc == 0, log
    assert "[CLEO-W512]" in log and "EMPTY network" in log and "[CLEO-E511]" not in log
    import gzip
    raw = gzip.open(os.path.join(O, "called_edges.tsv.gz"), "rt").read().splitlines()   # a valid gzip (Python reads it)
    assert len(raw) == 2 and raw[0].startswith("# CLEO: this step ran; 0 rows passed (no edge called at an estimated network FDR")
    assert "CLEO-W512" in raw[0] and "did not run" not in raw[0]
    got = tsv(os.path.join(O, "called_edges.tsv.gz"))
    assert len(got) == 0 and raw[1].split("\t") == list(got.columns)
    assert list(got.columns) == ["network", "node_1", "node_2", "type_1", "type_2", "edge_type", "strict", "strict_called", "prior",
                                 "pcor", "p_nonnull", "lfdr", "qval"]             # the columns of a non-empty network (strict_called)
    pr = tsv(os.path.join(O, "pagerank.tsv"))
    assert sorted(pr.node) == sorted(FEATS) and (pr.degree == 0).all() and np.allclose(pr.pagerank, 1 / P)
    sm = tsv(os.path.join(O, "summary.tsv")).iloc[0]
    assert sm.n_called == 0 and sm.n_strict == 0 and pd.isna(sm.realised_fdr) and pd.isna(sm.min_abs_pcor)


PINNED_W = "set.seed(42); w <- rnorm(n, 0, 0.0076); k <- round(0.02 * n); w[1:k] <- rnorm(k, 0, 0.05)"


def test_pinned_fdrtool_cutoff_batch2_like(syn):
    """A real monocyte case (one batch-2 donor: q <= 0.15 453 edges, P > 0.5 311, 142 q-called with P <= 0.5),
    reproduced synthetically: 31,125 pairs, null sd 0.0076 (the real kappa), 2 % signal N(0, 0.05). fdrtool's censoring
    cutoff is PINNED at the 99th percentile of |pcor| (fndr.cutoff's MAXPCT0 = 0.99): every pair below it gets
    lfdr >= 0.5, while the tail-area q-value (from the fitted model's F) keeps growing smoothly, so q <= 0.15 calls pairs
    with P(non-null) <= 0.5. The mean-lfdr rule only uses lfdr: it calls a subset of P > 0.5, runs (no E511)
    and its estimated network FDR is <= 0.15."""
    d = os.path.join(syn["d"], "pinned")
    ed, su = write_single(syn, d, PINNED_W, "pinned")
    chk = os.path.join(d, "chk.tsv")
    code = (f'suppressPackageStartupMessages(library(fdrtool)); n <- {P * (P - 1) // 2}; {PINNED_W}; '
            f'f <- fdrtool(w, statistic = "correlation", plot = FALSE, verbose = FALSE); '
            f'pin <- isTRUE(all.equal(unname(fdrtool:::fndr.cutoff(w, "correlation")), unname(quantile(abs(w), .99)))); '
            f'write.table(data.frame(pin = pin, nq = sum(f$qval <= .15), np = sum(f$lfdr < .5), nbad = sum(f$qval <= .15 & f$lfdr >= .5)), "{chk}", sep = "\t", row.names = FALSE)')
    r = subprocess.run([RSCRIPT, "-e", code], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    c = tsv(chk).iloc[0]
    assert c.pin and c.nbad > 50 and c.nq > c.np                    # the artefact is there (measured: 428 / 311 / 117)
    rc, log, O = call(syn, "single_S1", SPEC["single"], edges=ed, summary=su, tag="pinned")
    assert rc == 0 and "[CLEO-E511]" not in log, log
    got = tsv(os.path.join(O, "called_edges.tsv.gz"))
    e = tsv(ed)
    fd = fdrtool_direct(syn["d"], e.pcor.values)
    want = set(np.array(key(e.node_1, e.node_2))[mean_lfdr_rule(fd.lfdr.values, e.pcor.values, e.node_1.tolist(), e.node_2.tolist())])
    assert set(key(got.node_1, got.node_2)) == want and 0 < len(want) <= c.np
    assert (got.lfdr < 0.5).all() and got.lfdr.mean() <= FDR
    assert (got.qval <= FDR).all()                                  # here every called edge also has q <= 0.15


def test_sharp_separation_q_and_lfdr_disagree(syn):
    """A different fdrtool disagreement (NOT the 99 % pin: the cutoff here is 0.22, below the 99th percentile 0.27):
    a sharply separated strong signal (5 % of the pairs at |pcor| 0.15-0.30 on a 0.03 null). q <= 0.15 then includes
    pairs with lfdr >= 0.5 (the old q-value rule stopped with E511 here). The mean-lfdr rule calls a subset of P > 0.5
    and runs; local_p on the same table is unaffected."""
    ed, su = write_single(syn, os.path.join(syn["d"], "sep"),
                          "set.seed(42); w <- rnorm(n, 0, 0.03); k <- round(0.05 * n); w[1:k] <- runif(k, 0.15, 0.30) * sample(c(-1, 1), k, TRUE)", "sep")
    e = tsv(ed)
    fd = fdrtool_direct(syn["d"], e.pcor.values)
    assert ((fd.qval <= FDR) & (fd.lfdr >= 0.5)).sum() > 0                  # the q-value rule would call P <= 0.5 pairs
    rc, log, O = call(syn, "single_S1", SPEC["single"], edges=ed, summary=su, tag="sep_e")
    assert rc == 0 and "[CLEO-E511]" not in log, log
    got = tsv(os.path.join(O, "called_edges.tsv.gz"))
    assert len(got) > 0 and (got.lfdr < 0.5).all() and got.lfdr.mean() <= FDR
    rc, log, O = call(syn, "single_S1", SPEC["single"], mode="local_p", thr=0.5, edges=ed, summary=su, tag="sep_lp")
    assert rc == 0, log


# ── 2. the strict filter ───────────────────────────────────────────────────────────────────────────────────────────
def expected_edge_type(t1, t2):
    s = {t1, t2}
    if s == {"TF", "Enhancer"}:
        return "TF-enhancer"
    if s == {"HVG", "Enhancer"}:
        return "enhancer-gene"
    return "other"


def test_strict_filter(syn):
    rc, log, O = call(syn, "fused_S1", SPEC["fused"]("S1"))
    assert rc == 0, log
    got = tsv(os.path.join(O, "called_edges.tsv.gz"))
    exp = [expected_edge_type(FTYPE[a], FTYPE[b]) for a, b in zip(got.node_1, got.node_2)]
    assert got.edge_type.tolist() == exp
    assert (got.strict == (got.edge_type != "other")).all()
    assert set(got.edge_type) == {"TF-enhancer", "enhancer-gene", "other"}       # all three present in this network
    # never enhancer-enhancer, never TF/gene - TF/gene among the strict edges
    st = got[got.strict]
    assert ((st.type_1 == "Enhancer") ^ (st.type_2 == "Enhancer")).all()
    sm = tsv(os.path.join(O, "summary.tsv")).iloc[0]
    # the strict network has its OWN mean-lfdr call among the strict edges of the called set
    assert sm.n_strict_candidates == len(st) and np.isclose(sm.strict_candidates_mean_lfdr, st.lfdr.mean())
    want = mean_lfdr_rule(st.lfdr.values, st.pcor.values, st.node_1.tolist(), st.node_2.tolist())
    sc = got[got.strict_called]
    assert set(key(sc.node_1, sc.node_2)) == set(np.array(key(st.node_1, st.node_2))[want]) and 0 < len(sc) <= len(st)
    assert (sc.strict).all() and sm.n_strict == len(sc) and sm.n_tf_enhancer + sm.n_enhancer_gene == sm.n_strict
    assert np.isclose(sm.realised_fdr_strict, sc.lfdr.mean()) and sm.realised_fdr_strict <= FDR + 1e-12
    assert "FDR    [A/real fused_S1 strict]" in log and "STRICT [A/real fused_S1]" in log


WEAK_STRICT_W = ("ty0 <- c(rep('TF', 25), rep('HVG', 100), rep('Enhancer', 125)); ix <- which(upper.tri(diag(250)), arr.ind = TRUE); "
                 "st0 <- xor(ty0[ix[, 1]] == 'Enhancer', ty0[ix[, 2]] == 'Enhancer'); set.seed(42); w <- rnorm(n, 0, 0.03); "
                 "sig <- sample.int(n, n %/% 20); w[sig] <- w[sig] + rnorm(length(sig), 0, ifelse(st0[sig], 0.03, 0.08))")


def test_strict_call_when_strict_edges_are_weaker(syn):
    """The case this rule is for: strict (enhancer <-> TF / gene) edges are weaker than the rest of the called set,
    so the strict FILTER has a mean lfdr above 0.15 (0.21 here; Skin 0.19, real-data median 0.21); the strict CALL
    keeps the largest lfdr-ranked subset with mean lfdr <= 0.15 (written to called_edges.tsv.gz as strict_called)."""
    ed, su = write_single(syn, os.path.join(syn["d"], "weak_strict"), WEAK_STRICT_W, "weak_strict")
    rc, log, O = call(syn, "single_S1", SPEC["single"], edges=ed, summary=su, tag="weak_strict")
    assert rc == 0, log
    got = tsv(os.path.join(O, "called_edges.tsv.gz"))
    st = got[got.strict]
    assert st.lfdr.mean() > FDR                                    # the filter alone would report ~0.21
    want = mean_lfdr_rule(st.lfdr.values, st.pcor.values, st.node_1.tolist(), st.node_2.tolist())
    sc = got[got.strict_called]
    assert set(key(sc.node_1, sc.node_2)) == set(np.array(key(st.node_1, st.node_2))[want]) and 0 < len(sc) < len(st)
    sm = tsv(os.path.join(O, "summary.tsv")).iloc[0]
    assert sm.n_strict == len(sc) and sm.n_strict_candidates == len(st) and np.isclose(sm.strict_candidates_mean_lfdr, st.lfdr.mean())
    assert np.isclose(sm.realised_fdr_strict, sc.lfdr.mean()) and sm.realised_fdr_strict <= FDR
    # the strict network is called among the strict edges of the FULL called set only: it never adds a pair
    assert not (got.strict_called & ~got.strict).any()
    # PageRank runs on the strict CALL
    pr = tsv(os.path.join(O, "pagerank.tsv"))
    assert pr.degree.sum() == 2 * len(sc)


def test_edge_types_hand_table(syn):
    # pairs: TF-Enh, Enh-gene, gene-TF, Enh-Enh, TF-TF, gene-gene (written in both orientations: undirected)
    rc, out = lib_eval(syn, """
ft <- c(T = "TF", G = "HVG", E = "Enhancer", F = "Enhancer", U = "TF")
r <- call_edge_types(c("T", "E", "G", "E", "T", "G"), c("E", "G", "T", "F", "U", "G"), ft)
cat("ET", paste(r$edge_type, collapse = ","), "\\n"); cat("ST", paste(r$strict, collapse = ","), "\\n")
""", "types2")
    assert rc == 0, out
    assert "ET TF-enhancer,enhancer-gene,other,other,other,other" in out
    assert "ST TRUE,TRUE,FALSE,FALSE,FALSE,FALSE" in out


# ── 3. consensus: all / majority / k, sign flips ───────────────────────────────────────────────────────────────────
def test_consensus_hand_table(syn):
    # 5 samples, k = 3 (majority). rows: (a) 5 called +; (b) 3 called +, 2 called -; (c) 2 +, 2 -, 1 not called;
    # (d) 3 called - only; (e) 4 called but 2 +, 2 -, with k = 2 both signs qualify (tie -> smaller k-th lfdr)
    rc, out = lib_eval(syn, """
W <- rbind(c( .2,  .2,  .2,  .2,  .2), c( .2, .2, .2, -.2, -.2), c(.2, .2, -.2, -.2, .2), c(-.2, -.2, -.2, .1, .1), c(.2, .2, -.2, -.2, .0))
C <- rbind(c(TRUE, TRUE, TRUE, TRUE, TRUE), c(TRUE, TRUE, TRUE, TRUE, TRUE), c(TRUE, TRUE, TRUE, TRUE, FALSE),
           c(TRUE, TRUE, TRUE, FALSE, FALSE), c(TRUE, TRUE, TRUE, TRUE, FALSE))
L <- rbind(c(.01, .02, .03, .04, .05), c(.01, .02, .03, .04, .05), c(.01, .02, .03, .04, .05), c(.05, .04, .03, .5, .5),
           c(.10, .20, .01, .02, .9))
Q <- L / 2
for (k in c(3L, 2L, 5L)) { r <- call_consensus(C, W, L, Q, k)
  cat(sprintf("K%d in=%s sign=%s n=%s opp=%s conf=%s lfdr=%s\\n", k, paste(r$in_consensus, collapse = ","), paste(r$consensus_sign, collapse = ","),
              paste(r$n_samples_called, collapse = ","), paste(r$n_samples_called_opposite, collapse = ","),
              paste(r$sign_conflict, collapse = ","), paste(r$lfdr, collapse = ","))) }
""", "cons")
    assert rc == 0, out
    assert "K3 in=TRUE,TRUE,FALSE,TRUE,FALSE sign=1,1,0,-1,0 n=5,3,2,3,2 opp=0,2,2,0,2 conf=FALSE,FALSE,FALSE,FALSE,FALSE lfdr=0.03,0.03,NA,0.05,NA" in out
    # k = 2: row (c) both signs have 2 -> tie on counts, + k-th lfdr .02 vs - .04 -> +; row (e) + .20 vs - .02 -> -
    assert "K2 in=TRUE,TRUE,TRUE,TRUE,TRUE sign=1,1,1,-1,-1 n=5,3,2,3,2 opp=0,2,2,0,2 conf=FALSE,TRUE,TRUE,FALSE,TRUE lfdr=0.02,0.02,0.02,0.04,0.02" in out
    assert "K5 in=TRUE,FALSE,FALSE,FALSE,FALSE" in out


def python_consensus(called, W, k):
    pos = (called & (W > 0)).sum(1)
    neg = (called & (W < 0)).sum(1)
    return (pos >= k) | (neg >= k)


@pytest.mark.parametrize("k,kn", [("all", 3), ("majority", 2), (1, 1)])
def test_consensus_through_the_script(syn, k, kn):
    rc, log, O = call(syn, "consensus", SPEC["consensus"], k=k)
    assert rc == 0, log
    assert f"CONSENSUS k [A/real consensus]: same sign in >= {kn} of 3 samples (cleo.consensus_min_samples = {k})" in log
    e = tsv(os.path.join(syn["net"], "edges.tsv.gz"))
    W = np.column_stack([e[f"pcor_{s}"] for s in SMPS])
    called = np.column_stack([mean_lfdr_rule(fdrtool_direct(syn["d"], e[f"pcor_{s}"].values).lfdr.values, e[f"pcor_{s}"].values,
                                             e.node_1.tolist(), e.node_2.tolist()) for s in SMPS])
    want = set(np.array(key(e.node_1, e.node_2))[python_consensus(called, W, kn)])
    got = tsv(os.path.join(O, "called_edges.tsv.gz"))
    assert set(key(got.node_1, got.node_2)) == want          # a = 0: built-in prior pcor 0, nothing floored
    assert (got.k == kn).all() and (got.n_samples_called >= kn).all()
    sm = tsv(os.path.join(O, "summary.tsv")).iloc[0]
    assert sm.lfdr_basis == "consensus_kth_member" and pd.isna(sm.eta0)
    # realised_fdr = the HIGHEST member realised FDR (each member: mean lfdr of ITS called edges, own fit)
    strict = np.array([(FTYPE[a] == "Enhancer") != (FTYPE[b] == "Enhancer") for a, b in zip(e.node_1, e.node_2)])  # enh <-> TF / gene
    L = np.column_stack([fdrtool_direct(syn["d"], e[f"pcor_{s}"].values).lfdr.values for s in SMPS])
    mr = {s: L[called[:, j], j].mean() for j, s in enumerate(SMPS)}
    # each member's STRICT call: the mean-lfdr rule among the member's called strict edges
    ne = np.array(e.node_1.tolist()); n2 = np.array(e.node_2.tolist()); cs = np.zeros_like(called)
    for j, s in enumerate(SMPS):
        ii = np.flatnonzero(called[:, j] & strict)
        cs[ii, j] = mean_lfdr_rule(L[ii, j], e[f"pcor_{s}"].values[ii], ne[ii].tolist(), n2[ii].tolist())
    mrs = {s: L[cs[:, j], j].mean() for j, s in enumerate(SMPS)}
    assert all(v <= FDR + 1e-12 for v in mrs.values())
    assert np.isclose(sm.realised_fdr, max(mr.values()), atol=1e-12) and sm.realised_fdr <= FDR
    assert np.isclose(sm.realised_fdr_strict, max(mrs.values()), atol=1e-12)
    pm, pms = parse_members(sm.member_realised_fdr), parse_members(sm.member_realised_fdr_strict)
    assert list(pm) == SMPS and all(np.isclose(pm[s], mr[s], rtol=1e-5) for s in SMPS)       # printed to 6 significant digits
    assert all(np.isclose(pms[s], mrs[s], rtol=1e-5) for s in SMPS)
    assert np.isclose(sm.member_realised_fdr_mean, np.mean(list(mr.values()))) and np.isclose(sm.member_realised_fdr_strict_mean, np.mean(list(mrs.values())))
    assert np.isclose(sm.consensus_kth_member_lfdr_mean, got.lfdr.mean())                # the old number, under its own name
    assert np.isclose(sm.consensus_kth_member_lfdr_mean_strict, got[got.strict_called].lfdr.mean())
    # strict consensus = same sign in >= k members' STRICT calls, inside the full consensus with its sign
    ws = python_consensus(cs, W, kn)
    pm_, nm_ = cs & (W > 0), cs & (W < 0)
    pos, neg = pm_.sum(1), nm_.sum(1)
    kth = lambda m: np.array([np.sort(L[i][m[i]])[kn - 1] if m[i].sum() >= kn else np.inf for i in range(len(m))])
    lp, ln = kth(pm_), kth(nm_)                                   # tie (both signs >= k, equal counts): smaller k-th lfdr wins
    sgn = np.where((pos >= kn) & ((neg < kn) | (pos > neg) | ((pos == neg) & (lp <= ln))), 1, -1)
    gi = pd.Series(range(len(e)), index=key(e.node_1, e.node_2))
    full_sign = dict(zip(key(got.node_1, got.node_2), got.consensus_sign))
    want_s = {kk for kk in np.array(key(e.node_1, e.node_2))[ws] if kk in full_sign and full_sign[kk] == sgn[gi[kk]]}
    sc = got[got.strict_called]
    assert set(key(sc.node_1, sc.node_2)) == want_s and sm.n_strict == len(want_s) and sc.strict.all()
    # each member's value = that member's own network called alone (fused_<s> row)
    for s in SMPS:
        rc2, log2, O2 = call(syn, f"fused_{s}", SPEC["fused"](s))
        assert rc2 == 0, log2
        assert np.isclose(tsv(os.path.join(O2, "summary.tsv")).iloc[0].realised_fdr, mr[s], atol=1e-12)
    assert "Null fit [A/real consensus]" not in log            # no (wasted) fdrtool fit of the average for the consensus
    for s in SMPS:
        assert f"FDR    [A/real consensus member {s}]" in log and "-> OK" in log
    # per row: consensus sign, same-sign and opposite-sign counts = Python's, from the samples' own calls
    i = pd.Series(range(len(e)), index=key(e.node_1, e.node_2))[key(got.node_1, got.node_2)].values
    c, s = called[i], np.sign(W[i])
    sg = got.consensus_sign.values[:, None]
    assert ((c & (s == sg)).sum(1) == got.n_samples_called.values).all()
    assert ((c & (s == -sg)).sum(1) == got.n_samples_called_opposite.values).all()
    # sign flips (30 pairs flipped in S3): never in the "all" consensus; in majority / k = 1 they are, and wherever S3
    # called a flipped pair it is counted on the OPPOSITE side of the consensus sign
    flipped_in = syn["flip"] & set(key(got.node_1, got.node_2))
    if k == "all":
        assert not flipped_in
    else:
        assert flipped_in
        g = got[[x in syn["flip"] for x in key(got.node_1, got.node_2)]]
        if kn == 2:
            assert (g.n_samples_called_opposite >= 1).any()


# ── 4. majority arithmetic + E504 ──────────────────────────────────────────────────────────────────────────────────
def test_majority_arithmetic(syn):
    rc, out = lib_eval(syn, 'for (G in 1:8) cat(sprintf("G%d=%d ", G, consensus_k("majority", G, "g")$k)); cat("\\n")', "maj")
    assert rc == 0, out
    assert "G1=1 G2=2 G3=2 G4=3 G5=3 G6=4 G7=4 G8=5" in out          # strictly more than half: 5 -> 3, 6 -> 4, 8 -> 5
    rc, out = lib_eval(syn, 'cat(consensus_k("all", 6, "g")$k, consensus_k(2, 6, "g")$k, consensus_k("4", 6, "g")$k, "\\n")', "k")
    assert rc == 0 and "6 2 4" in out, out


@pytest.mark.parametrize("bad", ['"2.5"', '"most"', "9", "0", 'c("all", "majority")'])
def test_e504(syn, bad):
    """Invalid consensus_min_samples values stop the run."""
    rc, out = lib_eval(syn, f'consensus_k({bad}, 6, "g")', f"e504_{abs(hash(bad))}")
    assert rc != 0 and "[CLEO-E504]" in out, out


def test_e504_null_is_not_all(syn):
    # NULL used to become "all" silently; now an explicit config error
    rc, out = lib_eval(syn, 'consensus_k(NULL, 6, "g")', "e504_null")
    assert rc != 0 and "[CLEO-E504]" in out and "not set" in out, out


# ── 5. PageRank = igraph ───────────────────────────────────────────────────────────────────────────────────────────
@pytest.mark.parametrize("net", ["fused_S2", "consensus"])
def test_pagerank_matches_igraph(syn, net):
    import igraph as ig
    spec = SPEC["fused"]("S2") if net == "fused_S2" else SPEC["consensus"]
    rc, log, O = call(syn, net, spec, k="majority")
    assert rc == 0, log
    got = tsv(os.path.join(O, "called_edges.tsv.gz"))
    st = got[got.strict_called]                                              # PageRank on the strict CALL
    g = ig.Graph()
    g.add_vertices(FEATS)
    g.add_edges(list(zip(st.node_1, st.node_2)))
    wts = st.pcor.abs().tolist()
    pr = dict(zip(FEATS, g.pagerank(weights=wts, damping=DAMP, directed=False)))
    deg = dict(zip(FEATS, g.degree()))
    stren = dict(zip(FEATS, g.strength(weights=wts)))
    t = tsv(os.path.join(O, "pagerank.tsv"))
    assert sorted(t.node) == sorted(FEATS)                                   # every node, every type kept
    assert (t.node_type == t.node.map(FTYPE)).all()
    assert np.allclose(t.pagerank, t.node.map(pr), atol=1e-10)
    assert (t.degree == t.node.map(deg)).all() and np.allclose(t.strength, t.node.map(stren))
    assert t.pagerank.is_monotonic_decreasing and np.isclose(t.pagerank.sum(), 1)
    assert set(t[t.degree > 0].node_type) <= {"TF", "HVG", "Enhancer"} and (t[t.degree > 0].node_type == "Enhancer").any()


# ── 6. every new E / W code fires ──────────────────────────────────────────────────────────────────────────────────
def test_e511_called_edge_below_builtin_pcor(syn):
    # networks built at a = 0; the calling step is given a strong prior whose built-in pcor exceeds the weakest called
    # |pcor| of S1 (in a real run E510 at P > 0.5 would have stopped first: this is the q-called guard on its own)
    rc, log, O = call(syn, "fused_S1", SPEC["fused"]("S1"), a=0.3, tag="e511a")
    assert rc != 0 and "[CLEO-E511]" in log and "built-in prior pcor" in log, log
    assert not os.path.exists(os.path.join(O, "called_edges.tsv.gz"))


def test_lfdr_cut_bounds_the_called_set(syn):
    # the rule only takes pairs with P(non-null) > lfdr_cut: with lfdr_cut 0.99 every called edge has P > 0.99, no E511
    rc, log, O = call(syn, "fused_S1", SPEC["fused"]("S1"), lfdr_cut=0.99, tag="cut099")
    assert rc == 0 and "[CLEO-E511]" not in log, log
    got = tsv(os.path.join(O, "called_edges.tsv.gz"))
    assert len(got) > 0 and (1 - got.lfdr > 0.99).all()


@pytest.mark.parametrize("what", ["p", "mean"])
def test_e511_invariants_fire(syn, what):
    # the two by-construction invariants, fed a set the rule would never make (a guard against internal errors)
    body = ('call_safety(c(.3, .2), c(.9, .4), c(TRUE, TRUE), 0, 0.5, 0.9, "toy")' if what == "p"
            else 'call_check_realised(c(.1, .3), c(TRUE, TRUE), 0.15, "toy")')
    rc, out = lib_eval(syn, body, f"e511_{what}")
    assert rc != 0 and "[CLEO-E511]" in out, out
    assert ("P(non-null) <= 0.5" in out) if what == "p" else ("mean local FDR 0.2000 exceeds network_fdr 0.15" in out)


def test_strict_call_toy_known_answer(syn):
    """the strict network's own mean-lfdr call. Pairs 1-8 are called (keep); strict = pairs 2, 3, 5,
    6, 7, 9 (9 is NOT called, so never a candidate even with the smallest lfdr). Candidates 2 3 5 6 7 with lfdr .02 .30
    .10 .25 .05 -> sorted .02 .05 .10 .25 .30, running means .02 .035 .0567 .105 .144 -> all 5 at 0.15; at 0.10 the first
    3 (.0567; adding .25 gives .105). The strict call is inside keep & strict."""
    rc, out = lib_eval(syn, """
keep <- c(rep(TRUE, 8), FALSE, FALSE); strict <- c(FALSE, TRUE, TRUE, FALSE, TRUE, TRUE, TRUE, FALSE, TRUE, FALSE)
l <- c(.01, .02, .30, .03, .10, .25, .05, .04, .001, .01); w <- seq(.9, .1, length.out = 10)
r <- call_strict(l, w, letters[1:10], LETTERS[1:10], keep, strict, 0.15, 0.5)
cat(sprintf("S15 keep=%s cand=%d realised=%.4f\n", paste(which(r$keep), collapse = ","), r$n_candidates, r$realised))
r <- call_strict(l, w, letters[1:10], LETTERS[1:10], keep, strict, 0.10, 0.5)
cat(sprintf("S10 keep=%s realised=%.4f\n", paste(which(r$keep), collapse = ","), r$realised))
r <- call_strict(l, w, letters[1:10], LETTERS[1:10], keep & FALSE, strict, 0.15, 0.5)
cat(sprintf("S0 n=%d cand=%d\n", sum(r$keep), r$n_candidates))
""", "strict_toy")
    assert rc == 0, out
    assert "S15 keep=2,3,5,6,7 cand=5 realised=0.1440" in out
    assert "S10 keep=2,5,7 realised=0.0567" in out
    assert "S0 n=0 cand=0" in out


def test_e511_strict_realised_fires(syn):
    # the strict call's realised FDR is re-checked like the full one (E511, tolerance 1e-12)
    rc, out = lib_eval(syn, 'call_check_realised(c(.1, .3, .01), c(TRUE, TRUE, FALSE), 0.15, "toy strict")', "e511_strict")
    assert rc != 0 and "[CLEO-E511]" in out and "toy strict" in out, out


def test_zero_edge_member_is_excluded_and_said_so(syn):
    """a consensus member that called 0 edges is left out of the max / mean, and it says so: the member
    column lists "S3:0_edges_called_excluded" (never a bare NA) and the log has a MEMBER EXCLUDED line naming S3.
    S3's partial correlations are replaced by pure noise (no edge passes); k = majority (2 of 3)."""
    d = os.path.join(syn["d"], "zero_member")
    os.makedirs(d, exist_ok=True)
    src = f"""
source(file.path(snakemake@scriptdir, "cleo_common.R"))
e <- read_tsv_any("{syn['net']}/edges.tsv.gz"); set.seed(7); w <- rnorm(nrow(e), 0, 0.03)
e[, pcor_S3 := w][, p_nonnull_S3 := p_nonnull(w)$p]
cat("S3 P>0.5:", sum(e$p_nonnull_S3 > 0.5), "\n")
fwrite(e, "{d}/edges.tsv.gz", sep = "\t")
"""
    rc, log = run_r_rule("x", os.path.join(syn["d"], "tmp"), "make_zero_member", {}, [os.path.join(d, "x")], {}, src=src)
    assert rc == 0, log
    rc, log, O = call(syn, "consensus", SPEC["consensus"], k="majority", tag="zero_member", edges=os.path.join(d, "edges.tsv.gz"))
    assert rc == 0, log
    sm = tsv(os.path.join(O, "summary.tsv")).iloc[0]
    assert "S3:0_edges_called_excluded" in sm.member_realised_fdr and "S3:0_edges_called_excluded" in sm.member_realised_fdr_strict
    assert ":NA" not in sm.member_realised_fdr and ":NA" not in sm.member_realised_fdr_strict
    vals = {k: v for k, v in (x.split(":") for x in sm.member_realised_fdr.split(";"))}
    s12 = [float(vals["S1"]), float(vals["S2"])]
    assert np.isclose(sm.realised_fdr, max(s12), rtol=1e-5) and np.isclose(sm.member_realised_fdr_mean, np.mean(s12), rtol=1e-5)
    assert ("MEMBER EXCLUDED [A/real consensus]: member S3 called 0 edges (estimated network FDR <= 0.15): left out of the "
            "consensus realised_fdr (max) and member_realised_fdr_mean, listed as S3:0_edges_called_excluded") in log
    assert "MEMBER EXCLUDED [A/real consensus]: member S3 called 0 strict edges" in log
    assert "member S1 called 0" not in log and sm.n_called > 0


def test_check_realised_tolerates_summation_order(syn):
    """mean() and the rule's cumsum() / k sum decimal values differently. lfdr .01 .01 .43: the rule's running
    mean is 0.15 exactly (all 3 called at network_fdr 0.15), mean() is 0.15 + 2.8e-17, which raised a FALSE E511 before.
    Also a decimal grid of such sets, and a real violation (0.15 + 1e-9) that must still stop."""
    rc, out = lib_eval(syn, """
l <- c(.01, .01, .43); r <- call_mean_lfdr(l, c(.3, .2, .1), c("a", "b", "c"), c("x", "y", "z"), 0.15, 0.5)
cat(sprintf("A4 n=%d cm=%.20g mean_gt=%s\\n", sum(r$keep), r$realised, mean(l[r$keep]) > 0.15))
call_check_realised(l, r$keep, 0.15, "a4")
set.seed(42); nfalse <- 0L
for (it in 1:20000) { n <- sample(3:12, 1); x <- sample(1:49, n - 1, TRUE) / 100; last <- round(0.15 * n - sum(x), 2)
  if (last <= 0 || last >= 0.5) next
  x <- c(x, last); s <- call_mean_lfdr(x, seq_along(x) / 100, paste0("n", seq_along(x)), rep("z", n), 0.15, 0.5)
  if (sum(s$keep) == n && mean(x) > 0.15) { nfalse <- nfalse + 1L; call_check_realised(x, s$keep, 0.15, "grid") } }
cat(sprintf("A4GRID would-be false E511: %d, all passed\\n", nfalse))
call_check_realised(c(.15 + 1e-9, .15 + 1e-9), c(TRUE, TRUE), 0.15, "real")
""", "a4")
    assert rc != 0, out                                                    # the last call: a real violation stops
    assert "A4 n=3 cm=0.1499999999999999944" in out and "mean_gt=TRUE" in out, out
    assert "FDR    [a4]: 3 called" in out and "[a4]: 3 called | estimated network FDR (mean lfdr) 0.1500 <= 0.15 -> OK" in out
    n = int(re.search(r"A4GRID would-be false E511: (\d+), all passed", out).group(1))
    assert n > 50, out
    assert "[CLEO-E511]" in out and "real: the called set's mean local FDR 0.1500 exceeds network_fdr 0.15" in out


def test_local_p_does_not_apply_the_lfdr_cut_check(syn):
    # local_p is the old rule exactly: a cut below lfdr_cut is allowed there (only the built-in pcor check, as E510)
    rc, log, O = call(syn, "fused_S1", SPEC["fused"]("S1"), mode="local_p", thr=0.5, lfdr_cut=0.99, tag="lp_nolfdr")
    assert rc == 0, log


@pytest.mark.parametrize("how", ["missing", "empty", "unknown", "duplicated"])
def test_e512_node_type(syn, how):
    f = tsv(os.path.join(syn["d"], "features.tsv"))
    if how == "missing":
        f = f[f.feature != "chr1_1001_1500"]
    elif how == "empty":
        f.loc[f.feature == "G003", "type"] = ""
    elif how == "unknown":
        f.loc[f.feature == "G003", "type"] = "Gene"
    else:
        f = pd.concat([f, f.iloc[[0]]])
    p = os.path.join(syn["d"], f"features_{how}.tsv")
    f.to_csv(p, sep="\t", index=False)
    rc, log, O = call(syn, "fused_S1", SPEC["fused"]("S1"), features=p, tag=f"e512_{how}")
    assert rc != 0 and "[CLEO-E512]" in log, log


def test_e512_types_disagree(syn):
    e = tsv(os.path.join(syn["net"], "edges.tsv.gz"))
    e.loc[0, "type_1"] = "Enhancer" if e.loc[0, "type_1"] != "Enhancer" else "TF"
    p = os.path.join(syn["d"], "edges_types.tsv.gz")
    e.to_csv(p, sep="\t", index=False, compression="gzip")
    rc, log, O = call(syn, "fused_S1", SPEC["fused"]("S1"), edges=p, tag="e512_disagree")
    assert rc != 0 and "[CLEO-E512]" in log and "differ from the features table" in log, log


@pytest.mark.parametrize("how", ["column", "row", "na", "dup"])
def test_e513_not_an_all_pairs_table(syn, how):
    e = tsv(os.path.join(syn["net"], "edges.tsv.gz"))
    if how == "column":
        e = e.drop(columns="p_nonnull_S1")
    elif how == "row":
        e = e.iloc[1:]
    elif how == "na":
        e.loc[3, "pcor_S1"] = np.nan
    else:
        e = pd.concat([e, e.iloc[[5]].rename(columns={"node_1": "node_2", "node_2": "node_1"})])
    p = os.path.join(syn["d"], f"edges_{how}.tsv.gz")
    e.to_csv(p, sep="\t", index=False, compression="gzip")
    rc, log, O = call(syn, "fused_S1", SPEC["fused"]("S1"), edges=p, tag=f"e513_{how}")
    assert rc != 0 and "[CLEO-E513]" in log, log


def test_e514_saved_p_not_reproduced(syn):
    e = tsv(os.path.join(syn["net"], "edges.tsv.gz"))
    e.loc[7, "p_nonnull_S1"] = min(1.0, e.loc[7, "p_nonnull_S1"] + 1e-3)
    p = os.path.join(syn["d"], "edges_p.tsv.gz")
    e.to_csv(p, sep="\t", index=False, compression="gzip")
    rc, log, O = call(syn, "fused_S1", SPEC["fused"]("S1"), edges=p, tag="e514_p")
    assert rc != 0 and "[CLEO-E514]" in log and "refitted local FDR" in log, log


def test_e514_local_p_consensus_k_changed(syn):
    # networks built with consensus_min_samples = all; calling local_p with k = 1 must not silently mix the two
    rc, log, O = call(syn, "consensus", SPEC["consensus"], mode="local_p", thr=0.5, k=1, tag="e514_k")
    assert rc != 0 and "[CLEO-E514]" in log and "k = 1" in log, log


def test_e514_local_p_count_differs_from_summary(syn):
    s = tsv(os.path.join(syn["net"], "network_summary.tsv"))
    s.loc[(s.network == "S1") & (s.cut == 0.9), "edges"] += 1
    p = os.path.join(syn["d"], "summary_bad.tsv")
    s.to_csv(p, sep="\t", index=False)
    rc, log, O = call(syn, "fused_S1", SPEC["fused"]("S1"), mode="local_p", thr=0.9, summary=p, tag="e514_sum")
    assert rc != 0 and "[CLEO-E514]" in log, log


def test_w511_consensus_floor(syn):
    # The consensus uses the AVERAGE's pcor. With k = 1 it keeps edges called in one sample only, and the 30 pairs whose
    # sign flips in S3 average towards 0, so its weakest |pcor| sits far below every sample's weakest called |pcor|.
    # A built-in prior pcor in that window floors the consensus (W511, removed + counted) while every per-sample network
    # passes (no E511) and the network rule passes (E510 at every P cut). Networks rebuilt at that a.
    d = syn["d"]
    rc, log, O = call(syn, "consensus", SPEC["consensus"], k=1, tag="w511_probe_cons")
    assert rc == 0, log
    cons = tsv(os.path.join(O, "called_edges.tsv.gz"))
    lo = cons.pcor.abs().min()
    smin = []
    for s in SMPS:
        rc, log, O = call(syn, f"fused_{s}", SPEC["fused"](s), tag=f"w511_probe_{s}")
        assert rc == 0, log
        smin.append(tsv(os.path.join(O, "called_edges.tsv.gz")).pcor.abs().min())
    sm0 = tsv(os.path.join(syn["net"], "network_summary.tsv"))
    hi = min(min(smin), sm0[sm0.network.isin(SMPS)].min_abs_pcor.min())
    assert lo < hi, (lo, hi)
    from test_prior_floor import a_for, builtin_pcor
    pf = os.path.join(d, "prior_edges.tsv")
    a = a_for((lo + hi) / 2, pf, FEATS)
    bi = builtin_pcor(a, pf, FEATS)
    assert lo < bi < hi
    rc, log, Onet = build(d, "net_floor", a=a, k=1)
    assert rc == 0, log
    rc, log, O = call(syn, "consensus", SPEC["consensus"], k=1, a=a, tag="w511", net_dir=Onet)
    assert rc == 0, log
    assert "[CLEO-W511]" in log and "[CLEO-E511]" not in log
    got = tsv(os.path.join(O, "called_edges.tsv.gz"))
    sm = tsv(os.path.join(O, "summary.tsv")).iloc[0]
    assert sm.n_floored == (cons.pcor.abs() <= bi).sum() > 0
    assert (got.pcor.abs() > bi).all() and sm.n_called == len(cons) - sm.n_floored
    assert set(key(got.node_1, got.node_2)) == set(np.array(key(cons.node_1, cons.node_2))[cons.pcor.abs().values > bi])
    for s in SMPS:
        rc, log, O = call(syn, f"fused_{s}", SPEC["fused"](s), a=a, tag=f"w511_{s}", net_dir=Onet)
        assert rc == 0 and "[CLEO-E511]" not in log, log


# ── 7. regression: local_p = the current code, byte for byte ───────────────────────────────────────────────────────
def test_build_network_unchanged_by_consensus_k_refactor(syn):
    """build_network.R of this branch (consensus_k() from cleo_common.R) and of e00e794 (inline parsing) write
    byte-identical edges.tsv.gz / network_summary.tsv for k = all and k = 1 (the old code's two forms)."""
    old = subprocess.run(["git", "-C", REPO, "show", f"{BASE_BUILD}:workflow/scripts/05_cleo/build_network.R"], capture_output=True, text=True)
    if old.returncode != 0:
        pytest.skip(f"git history with {BASE_BUILD} not available (squashed repo)")
    for k in ("all", 1):
        rc, log, On = build(syn["d"], f"reg_new_{k}", k=k)
        assert rc == 0, log
        rc, log, Oo = build(syn["d"], f"reg_old_{k}", k=k, src=old.stdout)
        assert rc == 0, log
        import gzip
        for f in ("edges.tsv.gz", "network_summary.tsv"):
            rd = (lambda p: gzip.open(p).read()) if f.endswith(".gz") else (lambda p: open(p, "rb").read())
            assert rd(os.path.join(On, f)) == rd(os.path.join(Oo, f)), (k, f)


@pytest.mark.parametrize("cut", CUTS)
def test_local_p_called_sets_are_the_old_networks(syn, cut):
    e = tsv(os.path.join(syn["net"], "edges.tsv.gz"))
    for nm, spec, col, incol in [(f"fused_{s}", SPEC["fused"](s), f"p_nonnull_{s}", f"in_{s}") for s in SMPS] + \
                                [("average", SPEC["average"], "p_nonnull_average", "in_average"),
                                 ("consensus", SPEC["consensus"], "p_nonnull_consensus", "in_consensus")]:
        rc, log, O = call(syn, nm, spec, mode="local_p", thr=cut)
        assert rc == 0, log
        got = tsv(os.path.join(O, "called_edges.tsv.gz"))
        old = e[e[col] > cut]
        assert set(key(got.node_1, got.node_2)) == set(key(old.node_1, old.node_2)), nm
        if cut == max(CUTS):
            assert set(key(got.node_1, got.node_2)) == set(np.array(key(e.node_1, e.node_2))[e[incol].astype(bool)])
        assert f"LOCAL_P [A/real {nm}, P > {cut}]" in log
    rc, log, O = call(syn, "single_S1", SPEC["single"], mode="local_p", thr=cut)
    assert rc == 0, log
    es = tsv(os.path.join(syn["single"], "edges.tsv.gz"))
    got = tsv(os.path.join(O, "called_edges.tsv.gz"))
    assert set(key(got.node_1, got.node_2)) == set(np.array(key(es.node_1, es.node_2))[es.p_nonnull > cut])


def test_local_p_outputs_unchanged_by_option_e(syn):
    """local_p: call_network.R + call_lib.R of this branch vs 2a9a12b (q-value rule) write byte-identical
    called_edges.tsv.gz and pagerank.tsv for every network kind and both cuts. summary.tsv: the same numbers, with the
    FDR columns renamed (fdr_whole_mean_lfdr -> realised_fdr, fdr_strict_mean_lfdr -> realised_fdr_strict,
    fdr_whole_max_q -> max_qval) and lfdr_basis added (label fix). Consensus: the
    old k-th member mean is now consensus_kth_member_lfdr_mean(_strict); realised_fdr(_strict) = the highest member
    realised FDR (member = mean(1 - saved P) of ITS pairs with P > cut), checked here independently."""
    import gzip
    old = {f: subprocess.run(["git", "-C", REPO, "show", f"{BASE_CALL}:workflow/scripts/05_cleo/{f}"], capture_output=True, text=True)
           for f in ("call_network.R", "call_lib.R")}
    if any(r.returncode != 0 for r in old.values()):
        pytest.skip(f"git history with {BASE_CALL} not available (squashed repo)")
    lib = os.path.join(syn["d"], "old_call_lib.R")
    open(lib, "w").write(old["call_lib.R"].stdout)
    src = old["call_network.R"].stdout.replace('source(file.path(snakemake@scriptdir, "call_lib.R"))', f'source("{lib}")')
    assert src != old["call_network.R"].stdout
    ren = {"fdr_whole_mean_lfdr": "realised_fdr", "fdr_strict_mean_lfdr": "realised_fdr_strict", "fdr_whole_max_q": "max_qval"}
    nets = [(f"fused_{s}", SPEC["fused"](s)) for s in SMPS] + [("average", SPEC["average"]), ("consensus", SPEC["consensus"]),
                                                              ("single_S1", SPEC["single"])]
    for cut in CUTS:
        for nm, spec in nets:
            rc, log, On = call(syn, nm, spec, mode="local_p", thr=cut, tag=f"lpnew_{nm}_{cut}")
            assert rc == 0, log
            Oo = os.path.join(syn["d"], "called", f"lpold_{nm}_{cut}")
            src_dir = syn["single"] if nm.startswith("single") else syn["net"]
            st = strength(os.path.join(Oo, "prior_strength.yaml"), 0.0)
            rc, log = run_r_rule("x", os.path.join(syn["d"], "tmp"), "cleo_call_network",
                                 dict(edges=os.path.join(src_dir, "edges.tsv.gz"), summary=os.path.join(src_dir, "network_summary.tsv"),
                                      features=os.path.join(syn["d"], "features.tsv"), prior=os.path.join(syn["d"], "prior_edges.tsv"), strength=st),
                                 dict(edges=os.path.join(Oo, "called_edges.tsv.gz"), pagerank=os.path.join(Oo, "pagerank.tsv"),
                                      summary=os.path.join(Oo, "summary.tsv")),
                                 dict(spec=spec, mode="local_p", threshold=cut, consensus_min_samples="all", lfdr_cut=LFDR_CUT,
                                      safety_margin=MARGIN, damping=DAMP),
                                 dict(group="A", prior="real", call=f"p{cut}", network=nm), src=src)
            assert rc == 0, log
            assert gzip.open(os.path.join(On, "called_edges.tsv.gz")).read() == gzip.open(os.path.join(Oo, "called_edges.tsv.gz")).read(), (nm, cut)
            assert open(os.path.join(On, "pagerank.tsv"), "rb").read() == open(os.path.join(Oo, "pagerank.tsv"), "rb").read(), (nm, cut)
            a, b = tsv(os.path.join(On, "summary.tsv")), tsv(os.path.join(Oo, "summary.tsv")).rename(columns=ren)
            assert set(a.columns) - set(b.columns) == {"lfdr_basis", "n_strict_candidates", "strict_candidates_mean_lfdr", *MEMBER_COLS} \
                and set(b.columns) <= set(a.columns)
            assert a.n_strict[0] == a.n_strict_candidates[0]          # local_p: strict network = the strict filter
            assert "strict_called" not in tsv(os.path.join(On, "called_edges.tsv.gz")).columns
            if nm != "consensus":
                pd.testing.assert_frame_equal(a[b.columns], b, check_exact=True)
                assert all(pd.isna(a.iloc[0][c]) for c in MEMBER_COLS)
                continue
            same = [c for c in b.columns if c not in ("realised_fdr", "realised_fdr_strict")]
            pd.testing.assert_frame_equal(a[same], b[same], check_exact=True)
            assert a.consensus_kth_member_lfdr_mean[0] == b.realised_fdr[0]
            assert a.consensus_kth_member_lfdr_mean_strict[0] == b.realised_fdr_strict[0]
            e = tsv(os.path.join(syn["net"], "edges.tsv.gz"))
            st = np.array([(FTYPE[x] == "Enhancer") != (FTYPE[y] == "Enhancer") for x, y in zip(e.node_1, e.node_2)])
            mr = [(1 - e.loc[e[f"p_nonnull_{s}"] > cut, f"p_nonnull_{s}"]).mean() for s in SMPS]
            mrs = [(1 - e.loc[(e[f"p_nonnull_{s}"] > cut) & st, f"p_nonnull_{s}"]).mean() for s in SMPS]
            assert np.isclose(a.realised_fdr[0], max(mr), atol=1e-12) and np.isclose(a.realised_fdr_strict[0], max(mrs), atol=1e-12)
            assert np.isclose(a.member_realised_fdr_mean[0], np.mean(mr), atol=1e-12)


# ── 8. grouping: labels shared within a group (E007) + the table ───────────────────────────────────────────────────
def test_e007_mixed_group_labels():
    import sys
    sys.path.insert(0, os.path.join(REPO, "workflow", "scripts", "common"))
    import grouping as G
    m = pd.DataFrame([("a", "X", "16", "1"), ("b", "X", "65", "2"), ("c", "Y", "16", "1")],
                     columns=["Sample_ID", "Condition", "Timepoint", "Batch"]).set_index("Sample_ID", drop=False)
    levels = {"condition": ["Condition"], "replicate": ["Condition", "Timepoint"]}
    r = G.build_groups(m, levels)
    G.check_group_labels(m, r["levels"], r["level_groups"], r["samples_in_group"])         # Cleo's own groups pass
    # condition level: X = {a, b} is fine (Timepoint and Batch are not condition columns)
    assert r["samples_in_group"]["X"] == ["a", "b"]
    # a hand-made replicate group mixing timepoints must stop
    with pytest.raises(G.GroupingError) as e:
        G.check_group_labels(m, levels, {"replicate": ["bad"]}, {"bad": ["a", "b"]})
    assert e.value.code == "E007" and "Timepoint=16" in e.value.detail and "Timepoint=65" in e.value.detail
    rows = G.grouping_table(m, r["levels"], r["level_groups"], r["samples_in_group"])
    t = pd.DataFrame(rows)
    assert list(t.columns) == ["level", "group", "samples", "n", "fit", "columns", "labels", "reused_from_earlier_level"]
    x = t[(t.level == "condition") & (t.group == "X")].iloc[0]
    assert x.samples == "a,b" and x.n == 2 and x.fit == "fused" and x.labels == "Condition=X"
    y = t[(t.level == "replicate") & (t.group == "Y")].iloc[0]          # same samples as condition Y: reused
    assert y.reused_from_earlier_level and y.fit == "single_sample" and y.labels == "Condition=Y;Timepoint=16"


def test_registry_has_the_new_codes():
    reg = yaml.safe_load(open(os.path.join(REPO, "workflow", "scripts", "common", "error_registry.yaml")))
    assert {"E007", "E511", "E512", "E513", "E514", "W511", "W512"} <= set(reg)
    assert "majority" in reg["E504"]["fix"]
    doc = open(os.path.join(REPO, "docs", "ERRORS.md")).read()
    for c in ("e007", "e511", "e512", "e513", "e514", "w511", "w512"):
        assert '<a id="' + c + '"></a>' in doc, c


# ── 9. Snakefile wiring: dry runs (the {call} and {network} wildcards, both modes) ─────────────────────────────────
def _set_calling(run, **kw):
    p = os.path.join(run, "config", "config.yaml")
    c = yaml.safe_load(open(p))
    c["cleo"]["calling"].update(kw)
    yaml.safe_dump(c, open(p, "w"), sort_keys=False)


@pytest.mark.parametrize("mode,calls", [("global_fdr", ["fdr0.15"]), ("local_p", ["p0.5", "p0.9"])])
def test_dry_run_calling(tmp_path, mode, calls):
    from test_grouping import LEVELS, MONO, dry, jobs, make_run
    run = make_run(str(tmp_path / "run"), MONO, LEVELS)
    _set_calling(run, mode=mode)
    rc, out = dry(run, "cleo_all")
    assert rc == 0, out[-3000:]
    cn = jobs(out, "cleo_call_network")
    got = {(re.search(r"group=([^,\s]+)", wc).group(1), re.search(r"call=([^,\s]+)", wc).group(1),
            re.search(r"network=([^,\s]+)", wc).group(1)) for wc, _, _ in cn if "prior=real" in wc}
    # MONO: TrtA = a16x, a65, a16y (3 samples, fused); TrtA_16 = a16x, a16y; Ctrl = c0 (1 sample, ridge only)
    want = set()
    for c in calls:
        want |= {("TrtA", c, n) for n in ["fused_a16x", "fused_a65", "fused_a16y", "average", "consensus",
                                           "single_a16x", "single_a65", "single_a16y"]}
        want |= {("Ctrl", c, "ridge_c0")}
        want |= {("TrtA_16", c, n) for n in ["fused_a16x", "fused_a16y", "average", "consensus", "single_a16x", "single_a16y"]}
    assert want <= got
    assert not any(g == "Ctrl" and n == "single_c0" for g, _, n in got)    # 1-sample group: same fit, called once
    assert {c for _, c, _ in got} == set(calls)
    # inputs: a fused / average / consensus network reads the group table, a single one its own sample table
    for wc, inp, _ in cn:
        if "network=single_a65" in wc and "group=TrtA," in wc + ",":
            assert "sample_network/a65/edges.tsv.gz" in inp
        if "network=consensus" in wc and "group=TrtA," in wc + ",":
            assert "05_cleo/group/TrtA/" in inp and "/network/edges.tsv.gz" in inp
    assert len(jobs(out, "cleo_collect_calls")) == len(calls) * 7 * 2       # 7 groups x 2 prior arms
    assert len(jobs(out, "cleo_grouping_table")) == 1


def test_dry_run_rejects_unknown_calling_mode(tmp_path):
    from test_grouping import LEVELS, MONO, dry, make_run
    run = make_run(str(tmp_path / "run"), MONO, LEVELS)
    _set_calling(run, mode="lfdr")
    rc, out = dry(run, "cleo_all")
    assert rc != 0 and "global_fdr" in out
