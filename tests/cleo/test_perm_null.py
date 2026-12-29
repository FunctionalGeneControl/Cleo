"""No-prior PERMUTATION NULL calling (cleo.calling.mode perm_noprior): workflow/scripts/05_cleo/perm_lib.R,
perm_null.R and call_perm.R (via call_network.R). SYNTHETIC data only, seed 42.

Checks (brief section 7): the permutation FDR / q-values on a tiny example checked by hand; the null uses the SAME
penalties as the real fit and NO prior (the expected null counts are recomputed here independently: shuffles with the
script's seed, rags2ridges called directly with the identity target); the prior floor removes prior pairs only;
edge_type / edge_class on all 6 pair types; the paths rule (STAT4 example, a gene stop, no enhancer-enhancer step);
determinism (two runs byte-identical); an empty network (W512, every output written).
"""
import gzip
import os
import subprocess

import numpy as np
import pandas as pd
import pytest
import yaml

from cleo_helpers import RSCRIPT, SCRIPTS, read_table, run_r_rule

LIB = (f'suppressPackageStartupMessages({{library(data.table); library(rags2ridges)}}); '
       f'cleo_fail <- function(code, detail = "") stop(sprintf("[CLEO-%s] %s", code, detail), call. = FALSE); '
       f'source("{os.path.join(SCRIPTS, "perm_lib.R")}"); ')


def r(code):
    p = subprocess.run([RSCRIPT, "-e", LIB + code], capture_output=True, text=True)
    assert p.returncode == 0, p.stdout + p.stderr
    return p.stdout


# ── 1. permutation FDR + q-values, by hand ─────────────────────────────────────────────────────────────────────────────
def test_perm_fdr_tiny_example_by_hand():
    # |pcor| 0.9 0.8 0.7 0.6 0.5; expected null counts at or above each: 0, 0.5, 0.4 (impossible as counts, but the
    # q-step must handle a non-monotone FDR), 1.5, 3.5
    # R = 1 2 3 4 5 -> FDR = 0, 0.25, 0.1333, 0.375, 0.7; q = running min from the weak end: 0, 0.1333, 0.1333, 0.375, 0.7
    out = r('x <- perm_qvalues(c(0.9, 0.8, 0.7, 0.6, 0.5), c(0, 0.5, 0.4, 1.5, 3.5)); cat(sprintf("%.6f", x$q), sep = "\\n"); '
            'k <- perm_call(c(0.9, -0.8, 0.7, 0.6, -0.5), c(0, 0.5, 0.4, 1.5, 3.5), 0.15); '
            'cat("KEEP", k$keep, "\\n"); cat("CUT", k$cutoff, k$n_above, k$expected_null, sprintf("%.6f", k$estimated_fdr), "\\n")')
    q = [float(v) for v in out.split("KEEP")[0].split()]
    assert q == pytest.approx([0, 0.4 / 3, 0.4 / 3, 0.375, 0.7], abs=1e-6)
    assert "KEEP TRUE TRUE TRUE FALSE FALSE" in out
    assert "CUT 0.7 3 0.4 0.133333" in out          # lowest |pcor| with q <= 0.15 = 0.7; 3 edges; FDR = 0.4 / 3


def test_perm_exceed_ties_and_real_ties():
    out = r('cat(perm_exceed(c(0.5, 0.2, 0.9), c(0.1, 0.2, 0.2, 0.5, 0.7)), "\\n"); '
            'x <- perm_qvalues(c(0.5, 0.5, 0.1), c(1, 1, 3)); cat(x$R, "\\n"); cat(sprintf("%.4f", x$q), "\\n")')
    l1, l2, l3 = out.strip().splitlines()
    assert l1.split() == ["2", "4", "0"]               # >= counts ties as exceeding
    assert l2.split() == ["2", "2", "3"]               # tied real values share R
    assert l3.split() == ["0.5000", "0.5000", "1.0000"]


# ── 2. edge classes ───────────────────────────────────────────────────────────────────────────────────────────────────
def test_edge_class_on_all_six_types():
    out = r('t1 <- c("Enhancer", "HVG", "TF", "Enhancer", "TF", "HVG", "TF", "HVG", "TF"); '
            't2 <- c("HVG", "Enhancer", "Enhancer", "Enhancer", "HVG", "TF", "TF", "HVG", "TF"); '
            'et <- edge_type6(t1, t2); cat(paste(et, edge_class_of(et), sep = "="), sep = "\\n"); '
            'r <- try(edge_type6("TF", "Gene"), silent = TRUE); cat("BAD", inherits(r, "try-error"), "\\n")')
    got = out.strip().splitlines()
    assert got[:9] == ["enh-gene=direct_regulatory", "enh-gene=direct_regulatory", "enh-TF=direct_regulatory",
                       "enh-enh=conditional_coaccessibility", "TF-gene=indirect_regulatory", "TF-gene=indirect_regulatory",
                       "TF-TF=indirect_regulatory", "gene-gene=indirect_regulatory", "TF-TF=indirect_regulatory"]
    assert got[9].strip() == "BAD TRUE"


# ── 3. paths ──────────────────────────────────────────────────────────────────────────────────────────────────────────
def test_paths_stat4_example_gene_stop_enh_enh_excluded():
    # STAT4 - enh1 - NFKB2 - enh2 - IL1B (the brief's example); IL1B - enh3 exists but a path STOPS at a gene;
    # enh1 - enh4 - NFKB2 (enhancer-enhancer) must never be used; STAT4 - IL1B called (TF-gene) -> supported both ways
    out = r('types <- c(STAT4 = "TF", NFKB2 = "TF", IL1B = "HVG", enh1 = "Enhancer", enh2 = "Enhancer", enh3 = "Enhancer", enh4 = "Enhancer", G9 = "HVG"); '
            'n1 <- c("enh1", "NFKB2", "enh2", "enh2", "IL1B", "enh1", "enh4", "STAT4", "enh4"); '
            'n2 <- c("STAT4", "enh1", "NFKB2", "IL1B", "enh3", "enh4", "NFKB2", "IL1B", "G9"); '
            'w <- c(0.1, -0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9); pr <- c(TRUE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE); '
            'x <- call_paths(n1, n2, w, pr, types, 1000); fwrite(x$paths, "", sep = "\\t"); cat("N", x$n_paths, x$capped, x$complete_to_length, "\\n"); '
            'y <- call_paths(n1, n2, w, pr, types, 1); cat("CAP", y$n_paths, y$capped, y$complete_to_length, "\\n")')
    lines = out.strip().splitlines()
    rows = [l.split("\t") for l in lines[1:] if not l.startswith(("N ", "CAP"))]
    paths = {r_[0]: r_ for r_ in rows}
    assert set(paths) == {"STAT4|enh1|NFKB2", "STAT4|enh1|NFKB2|enh2|IL1B", "NFKB2|enh1|STAT4", "NFKB2|enh2|IL1B",
                          "NFKB2|enh4|G9", "STAT4|enh1|NFKB2|enh4|G9"}
    long = paths["STAT4|enh1|NFKB2|enh2|IL1B"]
    assert long[1:5] == ["STAT4", "IL1B", "HVG", "4"]
    assert long[5] == "+,-,+,+" and long[6] == "TRUE,FALSE,TRUE,FALSE" and long[7] == "TRUE"   # signs, prior, both ways
    assert paths["NFKB2|enh2|IL1B"][7] == "FALSE"
    assert not any("enh3" in p for p in paths)       # stops at the gene IL1B
    assert not any("enh1|enh4" in p or "enh4|enh1" in p for p in paths)   # no enhancer-enhancer step
    assert "N 6 FALSE 4" in out
    assert "CAP 1 TRUE 0" in out                     # capped at length 2: complete up to length 0


# ── synthetic single-sample + fused data for the scripts ────────────────────────────────────────────────────────────
FEATS = ["TF1", "TF2", "G1", "G2", "G3", "E1", "E2", "E3", "E4", "E5"]
TYPES = ["TF", "TF", "HVG", "HVG", "HVG", "Enhancer", "Enhancer", "Enhancer", "Enhancer", "Enhancer"]
PRIOR = [("E1", "TF1"), ("E1", "G1"), ("E2", "G2")]
LAM, A = 0.4, 0.1


def write_inputs(d, signal=True, smps=("S1", "S2")):
    os.makedirs(d, exist_ok=True)
    pd.DataFrame({"feature": FEATS, "type": TYPES}).to_csv(f"{d}/features.tsv", sep="\t", index=False)
    pd.DataFrame(PRIOR, columns=["node_1", "node_2"]).assign(sources="x", n_sources=1).to_csv(f"{d}/prior_edges.tsv", sep="\t", index=False)
    yaml.safe_dump(dict(target_type="prior", a=A, b=1 - A), open(f"{d}/prior_strength.yaml", "w"))
    rng = np.random.default_rng(42)
    for i, s in enumerate(smps):
        n = 90 + 10 * i
        X = rng.normal(size=(n, len(FEATS)))
        if signal:   # TF1 -> E1 -> G1, E2 - G2, TF2 - G3
            X[:, 5] += 0.9 * X[:, 0]; X[:, 2] += 0.9 * X[:, 5]; X[:, 3] += 0.8 * X[:, 6]; X[:, 4] += 0.7 * X[:, 1]
        X = (X - X.mean(0)) / X.std(0, ddof=1)
        df = pd.DataFrame(X, columns=FEATS); df.insert(0, "metacell", [f"{s}_mc{j}" for j in range(n)])
        df.to_parquet(f"{d}/{s}.parquet", index=False)
        pd.DataFrame({"sample": [s], "lambda_min": [LAM]}).to_csv(f"{d}/{s}.ridge.tsv", sep="\t", index=False)
    # real fits (prior target a = A): single-sample tables + a fused fit (lambda matrix diag LAM * n, fusion 5)
    code = (f'suppressPackageStartupMessages({{library(rags2ridges); library(data.table); library(arrow)}}); d <- "{d}"; '
            f'feats <- c({",".join(repr(f) for f in FEATS)}); types <- c({",".join(repr(t) for t in TYPES)}); smps <- c({",".join(repr(s) for s in smps)}); '
            'pe <- fread(file.path(d, "prior_edges.tsv")); A <- matrix(0, length(feats), length(feats), dimnames = list(feats, feats)); '
            'A[cbind(pe$node_1, pe$node_2)] <- 1; A[cbind(pe$node_2, pe$node_1)] <- 1; '
            f'Q <- {A} * (diag(rowSums(A)) - A) + {1 - A} * diag(length(feats)); '
            'Y <- lapply(smps, function(s) { x <- as.data.frame(read_parquet(file.path(d, paste0(s, ".parquet")))); m <- as.matrix(x[, -1]); rownames(m) <- x$metacell; m }); names(Y) <- smps; '
            'pc <- function(P) { m <- -cov2cor(P); diag(m) <- 1; m }; ut <- upper.tri(diag(length(feats))); idx <- which(ut, arr.ind = TRUE); '
            'base <- data.table(node_1 = feats[idx[, 1]], node_2 = feats[idx[, 2]], type_1 = types[idx[, 1]], type_2 = types[idx[, 2]], prior = A[ut] > 0); '
            'for (s in smps) { P <- ridgeP(covML(Y[[s]]), lambda = ' + str(LAM) + ', target = Q, type = "Alt"); e <- copy(base); e[, pcor := pc(P)[ut]]; e[, p_nonnull := 0.5]; e[, in_network := FALSE]; '
            '  dir.create(file.path(d, s), showWarnings = FALSE); fwrite(e, file.path(d, s, "edges.tsv.gz"), sep = "\\t"); '
            '  fwrite(data.table(network = s, cut = 0.5, edges = 0L), file.path(d, s, "network_summary.tsv"), sep = "\\t") }; '
            'ns <- sapply(Y, nrow); lam <- matrix(5, length(smps), length(smps), dimnames = list(smps, smps)); diag(lam) <- ' + str(LAM) + ' * ns; '
            'Pl <- ridgeP.fused(Slist = lapply(Y, covML), ns = ns, Tlist = rep(list(Q), length(smps)), lambda = lam, maxit = 1000L, verbose = FALSE); names(Pl) <- smps; '
            'saveRDS(list(Plist = Pl, lambda = lam, samples = smps, features = feats), file.path(d, "fusion_fit.rds")); '
            'g <- copy(base); W <- sapply(smps, function(s) pc(Pl[[s]])[ut]); for (s in smps) { g[[paste0("pcor_", s)]] <- W[, s]; g[[paste0("p_nonnull_", s)]] <- 0.5 }; '
            'g[, pcor_average := rowMeans(W)]; g[, p_nonnull_average := 0.5]; g[, p_nonnull_average_raw := 0.5]; g[, p_nonnull_consensus := 0.5]; g[, p_nonnull_consensus_raw := 0.5]; '
            'g <- g[order(-abs(pcor_average))]; dir.create(file.path(d, "group"), showWarnings = FALSE); fwrite(g, file.path(d, "group", "edges.tsv.gz"), sep = "\\t"); '
            'fwrite(data.table(network = c(smps, "average", "consensus"), cut = 0.5, edges = 0L), file.path(d, "group", "network_summary.tsv"), sep = "\\t")')
    p = subprocess.run([RSCRIPT, "-e", code], capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    return d


def run_null(d, out, unit="sample", sample="S1", B=40, block=True, smps=("S1", "S2")):
    common = dict(prior=f"{d}/prior_edges.tsv", strength=f"{d}/prior_strength.yaml", features=f"{d}/features.tsv")
    if unit == "sample":
        inp = dict(edges=f"{d}/{sample}/edges.tsv.gz", summary=f"{d}/{sample}/network_summary.tsv", matrices=[f"{d}/{sample}.parquet"],
                   ridge=[f"{d}/{sample}.ridge.tsv"], **common)
        par = dict(unit="sample", samples=[sample], key_root="05_cleo", n_perm=B, block_null=block, block_n_perm=B, seed=42, maxit=1000)
        wc = dict(group="A", prior="real", sample=sample)
    else:
        inp = dict(edges=f"{d}/group/edges.tsv.gz", summary=f"{d}/group/network_summary.tsv", fit=f"{d}/fusion_fit.rds",
                   matrices=[f"{d}/{s}.parquet" for s in smps], ridge=[f"{d}/{s}.ridge.tsv" for s in smps], **common)
        par = dict(unit="group", samples=list(smps), key_root="05_cleo", n_perm=B, block_null=block, block_n_perm=B, seed=42, maxit=1000)
        wc = dict(group="A", prior="real")
    o = dict(null=f"{out}/null.tsv.gz", summary=f"{out}/null_summary.tsv")
    rc, log = run_r_rule("perm_null.R", f"{out}/tmp", "cleo_perm_null", inp, o, par, wc)
    return rc, log, o


def run_call(d, nullo, out, net="single_S1", kind="sample", block=True, smps=("S1", "S2"), thr=0.15, mode="perm_noprior"):
    if kind == "sample":
        src = net.split("_", 1)[1]
        spec = dict(source=src, kind="sample", pcor_col="pcor", p_col="p_nonnull", p_raw_col="p_nonnull", members=[], floor=False, summary_network=src)
        edges, summ = f"{d}/{src}/edges.tsv.gz", f"{d}/{src}/network_summary.tsv"
    else:
        tag = net
        spec = dict(source="group", kind=kind, pcor_col="pcor_average", p_col=f"p_nonnull_{tag}", p_raw_col=f"p_nonnull_{tag}_raw",
                    members=list(smps), floor=True, summary_network=tag) if kind in ("average", "consensus") else None
        edges, summ = f"{d}/group/edges.tsv.gz", f"{d}/group/network_summary.tsv"
    inp = dict(null=nullo["null"], null_summary=nullo["summary"], edges=edges, summary=summ, features=f"{d}/features.tsv",
               prior=f"{d}/prior_edges.tsv", strength=f"{d}/prior_strength.yaml")
    o = {k: f"{out}/{v}" for k, v in dict(edges="called_edges.tsv.gz", pagerank="pagerank.tsv", summary="summary.tsv",
                                           paths="paths.tsv.gz", block="block_null.tsv", block_edges="block_edges.tsv.gz",
                                           pairs_q="pairs_q.tsv.gz").items()}
    par = dict(block_null=block, max_paths=1000, spec=spec, mode=mode, threshold=thr, consensus_min_samples="all",
               lfdr_cut=0.5, safety_margin=0.9, damping=0.85)
    rc, log = run_r_rule("call_network.R", f"{out}/tmp", "cleo_call_network", inp, o, par,
                         dict(group="A", prior="real", call=("block" if mode == "perm_block" else "perm") + str(thr), network=net))
    return rc, log, o


@pytest.fixture(scope="module")
def syn(tmp_path_factory):
    return write_inputs(str(tmp_path_factory.mktemp("perm")))


def independent_counts(d, nullf, unit, B, smps):
    """Expected null counts recomputed HERE: the script's seed, apply(Y, 2, sample) per sample, rags2ridges with the
    IDENTITY target at the real penalties (ridgeP lambda_min / ridgeP.fused with the fit's lambda matrix)."""
    code = (f'd <- "{d}"; library(arrow); smps <- c({",".join(repr(s) for s in smps)}); B <- {B}; '
            'Y <- lapply(smps, function(s) { x <- as.data.frame(read_parquet(file.path(d, paste0(s, ".parquet")))); as.matrix(x[, -1]) }); names(Y) <- smps; '
            'p <- ncol(Y[[1]]); ut <- upper.tri(diag(p)); pc <- function(P) { m <- -cov2cor(P); diag(m) <- 1; m[ut] }; '
            f'e <- fread(cmd = "gzip -dc {nullf}"); '
            f'key <- {repr("05_cleo|A|real|" + ("group" if unit == "group" else "sample_" + smps[0]) + "|main")}; set.seed(perm_seed(42, key)$seed); '
            'feats <- colnames(Y[[1]]); pk <- paste(feats[which(ut, arr.ind = TRUE)[, 1]], feats[which(ut, arr.ind = TRUE)[, 2]]); m <- match(paste(e$node_1, e$node_2), pk); '
            + ('fit <- readRDS(file.path(d, "fusion_fit.rds")); ns <- sapply(Y, nrow); '
               'g <- fread(cmd = paste("gzip -dc", file.path(d, "group", "edges.tsv.gz"))); stopifnot(identical(g$node_1, e$node_1)); '
               'cnt <- list(S1 = 0, S2 = 0, average = 0); '
               'for (b in 1:B) { Ys <- lapply(Y, function(y) apply(y, 2, sample)); '
               '  Pl <- ridgeP.fused(Slist = lapply(Ys, covML), ns = ns, Tlist = rep(list(diag(p)), 2), lambda = fit$lambda, maxit = 1000L, verbose = FALSE); '
               '  v <- list(S1 = pc(Pl[[1]]), S2 = pc(Pl[[2]])); v$average <- (v$S1 + v$S2) / 2; '
               '  for (n in names(cnt)) { r <- abs(g[[paste0("pcor_", n)]]); cnt[[n]] <- cnt[[n]] + sapply(r, function(t) sum(abs(v[[n]]) >= t)) } }; '
               'for (n in names(cnt)) cat(n, max(abs(cnt[[n]] / B - e[[paste0("null_exp_", n)]])), "\\n")'
               if unit == "group" else
               'g <- fread(cmd = paste("gzip -dc", file.path(d, smps[1], "edges.tsv.gz"))); cnt <- 0; '
               'for (b in 1:B) { Ys <- lapply(Y, function(y) apply(y, 2, sample)); '
               f'  v <- pc(ridgeP(covML(Ys[[1]]), lambda = {LAM}, target = diag(p), type = "Alt")); '
               '  cnt <- cnt + sapply(abs(g$pcor), function(t) sum(abs(v) >= t)) }; cat("single", max(abs(cnt / B - e$null_exp)), "\\n")'))
    return r(code)


def test_null_identity_target_same_penalties_single(syn, tmp_path):
    rc, log, o = run_null(syn, str(tmp_path / "n1"), B=30)
    assert rc == 0, log
    assert "CHECK" in log and "saved pcor vs a real refit at lambda_min" in log
    s = pd.read_csv(o["summary"], sep="\t")
    assert set(s.null) == {"main", "block"} and (s.target == "identity").all()
    assert s.penalties.str.contains(f"lambda_min {LAM}").all() and (s.n_perm == 30).all()
    out = independent_counts(syn, o["null"], "sample", 30, ["S1"])
    assert float(out.split()[1]) < 1e-12, out


def test_null_identity_target_same_penalties_fused(syn, tmp_path):
    rc, log, o = run_null(syn, str(tmp_path / "n2"), unit="group", B=15, block=False)
    assert rc == 0, log
    assert "a real refit at the fusion fit's lambda matrix vs its saved Plist" in log
    s = pd.read_csv(o["summary"], sep="\t")
    assert list(s.network) == ["S1", "S2", "average"] and len(set(s.seed)) == 1   # one null fused fit for every donor
    out = independent_counts(syn, o["null"], "group", 15, ["S1", "S2"])
    for line in out.strip().splitlines():
        assert float(line.split()[1]) < 1e-12, out


def test_null_refuses_other_penalties(syn, tmp_path):
    # a ridge table with another lambda: the saved pcors do not come from it -> E516 (never a null at other penalties)
    d = str(tmp_path / "bad")
    os.makedirs(d)
    pd.DataFrame({"sample": ["S1"], "lambda_min": [LAM * 3]}).to_csv(f"{d}/S1.ridge.tsv", sep="\t", index=False)
    inp_ridge = f"{d}/S1.ridge.tsv"
    common = dict(prior=f"{syn}/prior_edges.tsv", strength=f"{syn}/prior_strength.yaml", features=f"{syn}/features.tsv")
    rc, log = run_r_rule("perm_null.R", f"{d}/tmp", "cleo_perm_null",
                         dict(edges=f"{syn}/S1/edges.tsv.gz", summary=f"{syn}/S1/network_summary.tsv", matrices=[f"{syn}/S1.parquet"], ridge=[inp_ridge], **common),
                         dict(null=f"{d}/null.tsv.gz", summary=f"{d}/null_summary.tsv"),
                         dict(unit="sample", samples=["S1"], key_root="05_cleo", n_perm=3, block_null=False, block_n_perm=3, seed=42, maxit=1000),
                         dict(group="A", prior="real", sample="S1"))
    assert rc != 0 and "[CLEO-E516]" in log


def test_determinism_two_runs_byte_identical(syn, tmp_path):
    outs = []
    for t in ("a", "b"):
        rc, log, o = run_null(syn, str(tmp_path / t), B=10)
        assert rc == 0, log
        rc, log, c = run_call(syn, o, str(tmp_path / t / "call"))
        assert rc == 0, log
        outs.append([open(f, "rb").read() if not f.endswith(".gz") else gzip.open(f).read() for f in list(o.values()) + list(c.values())])
    assert outs[0] == outs[1]


def test_call_floor_prior_pairs_only_and_outputs(syn, tmp_path):
    # Make every pair look strongly non-null (expected null 0) so the call keeps every pair; then E1-TF1 (prior) and
    # E3-E4 (non-prior) are given |pcor| <= the built-in prior pcor: only the PRIOR pair is floored.
    d = str(tmp_path / "fl")
    os.makedirs(f"{d}/S1")
    e = read_table(f"{syn}/S1/edges.tsv.gz")
    for a, b, v in (("TF1", "E1", 0.001), ("E3", "E4", 0.002)):
        m = ((e.node_1 == a) & (e.node_2 == b)) | ((e.node_1 == b) & (e.node_2 == a))
        assert m.sum() == 1
        e.loc[m, "pcor"] = v
    e.to_csv(f"{d}/S1/edges.tsv.gz", sep="\t", index=False, compression="gzip")
    pd.read_csv(f"{syn}/S1/network_summary.tsv", sep="\t").to_csv(f"{d}/S1/network_summary.tsv", sep="\t", index=False)
    for f in ("features.tsv", "prior_edges.tsv", "prior_strength.yaml"):
        open(f"{d}/{f}", "w").write(open(f"{syn}/{f}").read())
    nl = e[["node_1", "node_2"]].assign(null_exp=0.0, block_null_exp=np.where(np.logical_xor(e.type_1 == "Enhancer", e.type_2 == "Enhancer"), 0.0, np.nan))
    nl.to_csv(f"{d}/null.tsv.gz", sep="\t", index=False, compression="gzip")
    pd.DataFrame({"network": ["S1", "S1"], "null": ["main", "block"], "n_perm": [7, 7], "seed": [1, 2], "seed_offset": [0, 1]}).to_csv(f"{d}/null_summary.tsv", sep="\t", index=False)
    rc, log, c = run_call(d, dict(null=f"{d}/null.tsv.gz", summary=f"{d}/null_summary.tsv"), f"{d}/call")
    assert rc == 0, log
    ce = read_table(c["edges"])
    keys = set(zip(ce.node_1, ce.node_2)) | set(zip(ce.node_2, ce.node_1))
    assert ("TF1", "E1") not in keys and ("E3", "E4") in keys
    s = pd.read_csv(c["summary"], sep="\t")
    assert s.n_floored[0] == 1 and s.n_called[0] == len(e) - 1 and "[CLEO-W511]" in log
    assert set(ce.edge_class) == {"direct_regulatory", "indirect_regulatory", "conditional_coaccessibility"}
    assert {"strict", "strict_called", "lfdr", "qval", "p_nonnull"}.isdisjoint(ce.columns)     # no fdrtool value (9b)
    assert s.n_direct_regulatory[0] + s.n_indirect_regulatory[0] + s.n_conditional_coaccessibility[0] == s.n_called[0]
    assert sum(s[f"n_{t}"][0] for t in ("enh_gene", "enh_TF", "enh_enh", "TF_gene", "gene_gene", "TF_TF")) == s.n_called[0]
    pr = pd.read_csv(c["pagerank"], sep="\t")
    assert len(pr) == len(FEATS) and (pr[pr.node_type == "Enhancer"].degree > 0).all()   # whole network, enhancers ranked
    assert s.seed[0] == "1" or s.seed[0] == 1


def test_empty_network(tmp_path):
    d = write_inputs(str(tmp_path / "noise"), signal=False)
    rc, log, o = run_null(d, f"{d}/null", B=20, block=True)
    assert rc == 0, log
    rc, log, c = run_call(d, o, f"{d}/call", thr=0.01)
    assert rc == 0, log
    first = gzip.open(c["edges"], "rt").readline()
    assert first.startswith("# CLEO: this step ran; 0 rows passed") and "[CLEO-W512]" in log
    assert read_table(c["edges"]).shape[0] == 0 and read_table(c["paths"]).shape[0] == 0
    s = pd.read_csv(c["summary"], sep="\t")
    assert s.n_called[0] == 0 and np.isnan(s.cutoff_abs_pcor[0]) and np.isnan(s.realised_fdr[0])
    assert os.path.exists(c["block"]) and len(pd.read_csv(c["pagerank"], sep="\t")) == len(FEATS)


def test_module12_edge_types_equal_perm_lib():
    """module 12 sources no module 05 code: ns_lib.R carries its own copy of the 6 pair types / 3 classes; it must give
    exactly perm_lib.R's answer on every type combination (and the same universe counts)."""
    ns = os.path.join(os.path.dirname(SCRIPTS), "12_network_summary")
    out = r(f'setClass("SM", representation(scriptdir = "character")); snakemake <- new("SM", scriptdir = "{ns}"); '
            f'suppressMessages(source(file.path("{ns}", "ns_lib.R"))); '
            'ty <- c("TF", "HVG", "Enhancer"); g <- expand.grid(a = ty, b = ty, stringsAsFactors = FALSE); '
            'cat(identical(ns_edge_type6(g$a, g$b), edge_type6(g$a, g$b)), identical(ns_edge_class(ns_edge_type6(g$a, g$b)), edge_class_of(edge_type6(g$a, g$b))), '
            'identical(sort(NS_EDGE_TYPES6), sort(EDGE_TYPES)), identical(NS_EDGE_CLASSES, EDGE_CLASSES), "\\n"); '
            'u <- ns_universe6(c(rep("TF", 3), rep("HVG", 4), rep("Enhancer", 3))); cat(u$by_type6, "|", u$by_class, "\\n")')
    l1, l2 = out.strip().splitlines()[-2:]
    assert l1.split() == ["TRUE"] * 4
    assert l2.split() == ["12", "9", "3", "12", "6", "3", "|", "21", "21", "3"]


# ── no build gate, q_perm everywhere, the block-null call ─────────────────────────────────────────────────────────────────
def run_build_sample(d, out, mode, a=None):
    st = f"{d}/prior_strength.yaml"
    if a is not None:
        st = f"{out}/strength.yaml"; os.makedirs(out, exist_ok=True)
        yaml.safe_dump(dict(target_type="prior", a=a, b=1 - a), open(st, "w"))
    o = dict(edges=f"{out}/edges.tsv.gz", summary=f"{out}/network_summary.tsv", graph=f"{out}/network.graphml")
    rc, log = run_r_rule("build_sample_network.R", f"{out}/tmp", "cleo_build_sample_network",
                         dict(matrix=f"{d}/S1.parquet", ridge=f"{d}/S1.ridge.tsv", prior=f"{d}/prior_edges.tsv", strength=st, features=f"{d}/features.tsv"),
                         o, dict(p_cuts=[0.5, 0.9], group_samples=["S1", "S2"], calling_mode=mode), dict(group="A", prior="real", sample="S1"))
    return rc, log, o


def test_build_perm_has_no_fdrtool_and_no_not_built_gate(syn, tmp_path):
    # global_fdr: fdrtool P column + per-cut rows (and the floor check at each cut); perm_noprior: the
    # network is always built, no P / per-cut / status column, no SAFETY line (the gate is not run), even at a = 0.9
    rc, log, o = run_build_sample(syn, str(tmp_path / "g"), "global_fdr", a=0.9)
    assert rc == 0 and "p_nonnull" in read_table(o["edges"]).columns and "SAFETY [S1, P > 0.5]" in log, log
    assert len(pd.read_csv(o["summary"], sep="\t")) == 2
    rc, log, o = run_build_sample(syn, str(tmp_path / "p"), "perm_noprior", a=0.9)
    assert rc == 0, log
    e = read_table(o["edges"])
    assert list(e.columns) == ["node_1", "node_2", "type_1", "type_2", "prior", "pcor"] and len(e) == 45
    s = pd.read_csv(o["summary"], sep="\t")
    assert len(s) == 1 and s.calling_mode[0] == "perm_noprior" and "status" not in s.columns and "SAFETY" not in log and "eta0" not in log


def test_build_network_perm_every_donor_in_the_average(syn, tmp_path):
    out = str(tmp_path / "bn")
    o = dict(edges=f"{out}/edges.tsv.gz", summary=f"{out}/network_summary.tsv", graph=f"{out}/network.graphml")
    rc, log = run_r_rule("build_network.R", f"{out}/tmp", "cleo_build_network",
                         dict(fit=[f"{syn}/fusion_fit.rds"], matrices=[], ridge=[], prior=f"{syn}/prior_edges.tsv",
                              strength=f"{syn}/prior_strength.yaml", features=f"{syn}/features.tsv"),
                         o, dict(p_cuts=[0.5, 0.9], samples=["S1", "S2"], consensus_min_samples="all", calling_mode="perm_noprior"),
                         dict(group="A", prior="real"))
    assert rc == 0, log
    e = read_table(o["edges"])
    assert not [c for c in e.columns if c.startswith(("p_nonnull", "in_", "prior_floor"))]
    assert np.allclose(e.pcor_average, (e.pcor_S1 + e.pcor_S2) / 2, atol=1e-12)
    assert set(pd.read_csv(o["summary"], sep="\t").network) == {"S1", "S2", "average", "consensus"}


def test_pairs_q_every_pair_and_block_call(syn, tmp_path):
    rc, log, o = run_null(syn, str(tmp_path / "n"), B=25, block=True)
    assert rc == 0, log
    rc, log, c = run_call(syn, o, str(tmp_path / "main"))
    assert rc == 0, log
    pq = read_table(c["pairs_q"]); ce = read_table(c["edges"])
    assert len(pq) == 45 and pq.q_perm.notna().all() and pq.called.sum() == len(ce)
    assert ((pq.q_perm <= 0.15) == pq.called).all()                       # no prior pair is floored in this world
    be = read_table(c["block_edges"]); bt = pd.read_csv(c["block"], sep="\t")
    assert (be.edge_class == "direct_regulatory").all()
    main_direct = set(zip(ce[ce.edge_class == "direct_regulatory"].node_1, ce[ce.edge_class == "direct_regulatory"].node_2))
    assert set(zip(be[be.main_called].node_1, be[be.main_called].node_2)) == main_direct
    assert bt.n_both[0] + bt.n_block_only[0] == bt.n_called[0] == be.block_called.sum()
    assert bt.n_both[0] + bt.n_main_only[0] == bt.n_main_direct[0] == len(main_direct)
    # the block call AS the network (block_null.downstream): direct edges only, q_perm = q_block, NA for other pairs
    rc, log, cb = run_call(syn, o, str(tmp_path / "blk"), mode="perm_block")
    assert rc == 0, log
    cbe = read_table(cb["edges"]); pqb = read_table(cb["pairs_q"])
    assert (cbe.edge_class == "direct_regulatory").all() and len(cbe) == bt.n_called[0]
    assert pqb[pqb.edge_class != "direct_regulatory"].q_perm.isna().all() and pqb[pqb.edge_class == "direct_regulatory"].q_perm.notna().all()
    sb = pd.read_csv(cb["summary"], sep="\t")
    assert sb["mode"][0] == "perm_block" and sb.fdr_pairs[0] == "direct_regulatory"


def test_block_null_downstream_dry_run(tmp_path):
    """block_null.downstream: false (default) adds no job; true adds the block<fdr> call with every downstream job."""
    import shutil
    import re as _re
    from cleo_helpers import REPO
    smk = os.path.join(os.path.dirname(os.path.realpath(__import__("sys").executable)), "snakemake")
    counts = {}
    for ds in (False, True):
        run = str(tmp_path / f"w{int(ds)}")
        os.makedirs(os.path.join(run, "config"))
        for dd in ("workflow", ".test", "resources"):
            shutil.copytree(os.path.join(REPO, dd), os.path.join(run, dd), symlinks=True)
        shutil.rmtree(os.path.join(run, ".test", "output"), ignore_errors=True)
        for f in os.listdir(os.path.join(REPO, "config")):
            if os.path.isfile(os.path.join(REPO, "config", f)):      # files only (config/demo/ is a folder)
                shutil.copy(os.path.join(REPO, "config", f), os.path.join(run, "config", f))
        subprocess.run(["bash", ".test/make_dryrun_inputs.sh"], cwd=run, check=True, capture_output=True)
        cp = os.path.join(run, ".test", "config", "config.yaml")
        txt = open(cp).read()
        assert "      downstream: false" in txt
        open(cp, "w").write(txt.replace("      downstream: false", f"      downstream: {str(ds).lower()}", 1))
        p = subprocess.run([smk, "all", "-n", "--configfile", ".test/config/config.yaml"], cwd=run, capture_output=True, text=True)
        assert p.returncode == 0, (p.stdout + p.stderr)[-3000:]
        counts[ds] = {m.group(1): int(m.group(2)) for m in _re.finditer(r"^([a-z_]+)\s+(\d+)$", p.stdout, _re.M)}
        counts[ds]["_blk"] = len(_re.findall(r"called/block0\.15/", p.stdout))
    f, t = counts[False], counts[True]
    assert f["_blk"] == 0 and t["_blk"] > 0
    assert t["cleo_call_network"] == 2 * f["cleo_call_network"] and t["cleo_collect_calls"] == 2 * f["cleo_collect_calls"]
    assert t["cleo_perm_null_group"] == f["cleo_perm_null_group"]          # the same nulls (no extra fits)


def test_consensus_paths_and_q_use_consensus_sign(tmp_path):
    """k = majority (2 of 3) with a sign disagreement. TF1-E1 is + in S1 and S2 (called) and
    strongly - in S3, so pcor_average is NEGATIVE but consensus_sign is +. The paths table must use consensus_sign (signs
    "+,+" for TF1|E1|G1), and pairs_q's consensus q must be the k-th member q of the + sign."""
    d = str(tmp_path)
    feats = ["TF1", "E1", "G1", "G2"]; types = ["TF", "Enhancer", "HVG", "HVG"]
    pd.DataFrame({"feature": feats, "type": types}).to_csv(f"{d}/features.tsv", sep="\t", index=False)
    open(f"{d}/prior_edges.tsv", "w").write("node_1\tnode_2\tsources\tn_sources\n")
    yaml.safe_dump(dict(target_type="identity", a=0, b=1), open(f"{d}/strength.yaml", "w"))
    pairs = [("TF1", "E1"), ("TF1", "G1"), ("TF1", "G2"), ("E1", "G1"), ("E1", "G2"), ("G1", "G2")]
    W = {"S1": [0.3, 0.01, 0.01, 0.3, 0.01, 0.01], "S2": [0.3, 0.01, 0.01, 0.3, 0.01, 0.01], "S3": [-0.9, 0.01, 0.01, 0.3, 0.01, 0.01]}
    e = pd.DataFrame(pairs, columns=["node_1", "node_2"]).assign(type_1=[dict(zip(feats, types))[a] for a, _ in pairs],
                                                               type_2=[dict(zip(feats, types))[b] for _, b in pairs], prior=False)
    for s, w in W.items():
        e[f"pcor_{s}"] = w
    e["pcor_average"] = e[[f"pcor_{s}" for s in W]].mean(axis=1)
    e["consensus_same_sign"] = False
    e.to_csv(f"{d}/edges.tsv.gz", sep="\t", index=False, compression="gzip")
    pd.DataFrame({"network": ["S1", "S2", "S3", "average", "consensus"], "calling_mode": "perm_noprior"}).to_csv(f"{d}/network_summary.tsv", sep="\t", index=False)
    strong = np.array([abs(v) >= 0.3 for v in W["S1"]])
    nl = e[["node_1", "node_2"]].copy()
    for s, w in W.items():
        nl[f"null_exp_{s}"] = np.where(np.abs(np.array(w)) >= 0.3, 0.0, 1000.0)
        nl[f"block_null_exp_{s}"] = np.where(e.type_1.eq("Enhancer") ^ e.type_2.eq("Enhancer"), nl[f"null_exp_{s}"], np.nan)
    nl["null_exp_average"] = np.where(strong, 0.0, 1000.0)
    nl["block_null_exp_average"] = np.where(e.type_1.eq("Enhancer") ^ e.type_2.eq("Enhancer"), nl["null_exp_average"], np.nan)
    nl.to_csv(f"{d}/null.tsv.gz", sep="\t", index=False, compression="gzip")
    pd.DataFrame([dict(network=n, null=w, n_perm=5, seed=1, seed_offset=0) for n in ["S1", "S2", "S3", "average"] for w in ("main", "block")]).to_csv(f"{d}/null_summary.tsv", sep="\t", index=False)
    o = {k: f"{d}/out/{v}" for k, v in dict(edges="called_edges.tsv.gz", pagerank="pagerank.tsv", summary="summary.tsv", paths="paths.tsv.gz",
                                           block="block_null.tsv", block_edges="block_edges.tsv.gz", pairs_q="pairs_q.tsv.gz").items()}
    spec = dict(source="group", kind="consensus", pcor_col="pcor_average", p_col="p_nonnull_consensus", p_raw_col="p_nonnull_consensus_raw",
                members=["S1", "S2", "S3"], floor=True, summary_network="consensus")
    rc, log = run_r_rule("call_network.R", f"{d}/tmp", "cleo_call_network",
                         dict(null=f"{d}/null.tsv.gz", null_summary=f"{d}/null_summary.tsv", edges=f"{d}/edges.tsv.gz", summary=f"{d}/network_summary.tsv",
                              features=f"{d}/features.tsv", prior=f"{d}/prior_edges.tsv", strength=f"{d}/strength.yaml"),
                         o, dict(block_null=True, max_paths=1000, spec=spec, mode="perm_noprior", threshold=0.15, consensus_min_samples="majority",
                                 lfdr_cut=0.5, safety_margin=0.9, damping=0.85),
                         dict(group="A", prior="identity", call="perm0.15", network="consensus"))
    assert rc == 0, log
    ce = read_table(o["edges"]).set_index(["node_1", "node_2"])
    assert ce.loc[("TF1", "E1"), "pcor"] < 0 and ce.loc[("TF1", "E1"), "consensus_sign"] == 1 and ce.loc[("TF1", "E1"), "k"] == 2
    pa = read_table(o["paths"]).set_index("path")
    assert pa.loc["TF1|E1|G1", "signs"] == "+,+"                      # consensus_sign, not sign(pcor_average)
    pq = read_table(o["pairs_q"]).set_index(["node_1", "node_2"])
    assert pq.loc[("TF1", "E1"), "q_perm"] == 0 and bool(pq.loc[("TF1", "E1"), "called"])
