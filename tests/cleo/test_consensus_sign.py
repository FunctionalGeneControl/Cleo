"""Consensus edge SIGN = consensus_sign, the members' agreed sign, not sign(pcor_average).
A hand-built T2D-like MAJORITY case: 5 members, consensus_min_samples
majority (k = 3). One pair is called POSITIVE in 3 members (pcor 0.30 against a narrow null, sd 0.02) and is strongly
NEGATIVE but NOT called in the 2 others (pcor -0.54 against a wide null, sd 0.3), so its average pcor is NEGATIVE
(-0.03). The REAL call_network.R calls it into the consensus with consensus_sign +1 and logs the mismatch; module 05's
read_called() (compare_lib.R) then gives it +1, never the average's -1; and a global_fdr file without strict_called
stops with CLEO-E562 (no silent fallback to the strict filter)."""
import os

import pandas as pd

from cleo_helpers import read_table, run_r_rule

MEMBERS = ["s1", "s2", "s3", "s4", "s5"]

BUILD = r"""
source(file.path(snakemake@scriptdir, "cleo_common.R"))
set.seed(42)
d <- "{d}"
f <- c(sprintf("TF%02d", 1:14), sprintf("G%02d", 1:14), sprintf("E%02d", 1:14))
ty <- rep(c("TF", "HVG", "Enhancer"), each = 14)
fwrite(data.table(feature = f, type = ty), file.path(d, "sf.tsv"), sep = "\t")
fwrite(data.table(node_1 = character(0), node_2 = character(0), sources = character(0), n_sources = integer(0)), file.path(d, "pe.tsv"), sep = "\t")
yaml::write_yaml(list(group = "T2D", prior = "identity", target_type = "identity", a = 0, b = 1, choice_rule = "no_prior"), file.path(d, "st.yaml"))
ut <- which(upper.tri(diag(length(f))), arr.ind = TRUE)
e <- data.table(node_1 = f[ut[, 1]], node_2 = f[ut[, 2]], type_1 = ty[ut[, 1]], type_2 = ty[ut[, 2]], prior = FALSE)
tgt <- which(e$node_1 == "TF01" & e$node_2 == "E01")
source(file.path(snakemake@scriptdir, "call_lib.R"))
strong <- setdiff(seq(5, nrow(e), by = 23), tgt)[1:30]          # a few other strong edges: a stable fit of the narrow members
# the first seed (from 42) where the target is CALLED in members 1-3 and NOT called in 4-5 by the call's own rule (fdrtool
# null + mean lfdr <= 0.15): the scenario is checked here, not assumed
for (sd_ in 42:400) {
  set.seed(sd_)
  W <- sapply(1:5, function(i) { w <- if (i <= 3) rnorm(nrow(e), 0, 0.02) else pmin(pmax(rnorm(nrow(e), 0, 0.3), -0.95), 0.95)
    if (i <= 3) w[strong] <- 0.3
    w[tgt] <- if (i <= 3) 0.3 else -0.54; w })
  kp <- sapply(1:5, function(i) { f <- call_fdr_fit(W[, i]); call_mean_lfdr(f$lfdr, W[, i], e$node_1, e$node_2, 0.15, 0.5)$keep[tgt] })
  if (all(kp[1:3]) && !any(kp[4:5])) break
}
cat(sprintf("SEED %d: target called in members %s\n", sd_, paste(which(kp), collapse = ",")))
for (i in 1:5) { s <- sprintf("s%d", i); e[[paste0("pcor_", s)]] <- W[, i]; e[[paste0("p_nonnull_", s)]] <- p_nonnull(W[, i])$p }
e[, pcor_average := rowMeans(W)]
e[, `:=`(p_nonnull_average = 0, p_nonnull_average_raw = 0, p_nonnull_consensus = 0, p_nonnull_consensus_raw = 0)]
fwrite(e, file.path(d, "edges.tsv.gz"), sep = "\t")
fwrite(data.table(network = "consensus", cut = 0.5, edges = 0), file.path(d, "network_summary.tsv"), sep = "\t")
cat(sprintf("TARGET pcor_average %.4f\n", e$pcor_average[tgt]))
"""


def test_majority_consensus_sign_through_the_real_call_and_reader(tmp_path):
    d = str(tmp_path)
    rc, log = run_r_rule("x", f"{d}/t", "build", {}, [f"{d}/dummy"], {}, src=BUILD.replace("{d}", d))
    assert rc == 0, log
    assert "TARGET pcor_average -0.03" in log
    o = dict(edges=f"{d}/called/fdr0.15/consensus/called_edges.tsv.gz", pagerank=f"{d}/called/fdr0.15/consensus/pagerank.tsv",
             summary=f"{d}/called/fdr0.15/consensus/summary.tsv")
    spec = dict(kind="consensus", pcor_col="pcor_average", p_col="p_nonnull_consensus", p_raw_col="p_nonnull_consensus_raw",
                members=MEMBERS, floor=True, summary_network="consensus")
    rc, log = run_r_rule("call_network.R", f"{d}/t", "cleo_call_network",
                         dict(edges=f"{d}/edges.tsv.gz", summary=f"{d}/network_summary.tsv", features=f"{d}/sf.tsv", prior=f"{d}/pe.tsv",
                              strength=f"{d}/st.yaml"), o,
                         dict(spec=spec, mode="global_fdr", threshold=0.15, consensus_min_samples="majority", lfdr_cut=0.5,
                              safety_margin=0.9, damping=0.85),
                         dict(group="T2D", prior="identity", call="fdr0.15", network="consensus"))
    assert rc == 0, log
    assert "CONSENSUS k [T2D/identity consensus]: same sign in >= 3 of 5 samples" in log
    c = read_table(o["edges"], sep="\t")
    t = c[(c.node_1 == "TF01") & (c.node_2 == "E01")]
    assert len(t) == 1 and t.consensus_sign.iloc[0] == 1 and t.pcor.iloc[0] < 0 and t.n_samples_called.iloc[0] == 3
    n_mis = int(((c.pcor > 0).astype(int) * 2 - 1 != c.consensus_sign).sum())
    assert n_mis >= 1 and f"CONSENSUS SIGN [T2D/identity consensus]: {n_mis} of {len(c)} called edge(s) have sign(pcor_average) != consensus_sign" in log
    # module 05's reader: the consensus edge's sign is +1 (consensus_sign), in the full and the strict network
    rc, log = run_r_rule("x", f"{d}/t", "reader", {}, [f"{d}/dummy2"], {}, src=f"""
source(file.path(snakemake@scriptdir, "cleo_common.R")); source(file.path(snakemake@scriptdir, "compare_lib.R"))
r <- read_called("{o['edges']}", "fdr0.15", "consensus")
cat(sprintf("SIGN %s | STRICT %s\\n", r$full[["TF01|E01"]], if ("TF01|E01" %in% names(r$strict)) r$strict[["TF01|E01"]] else "absent"))
""")
    assert rc == 0, log
    assert "SIGN 1 |" in log and "STRICT -1" not in log and "CONSENSUS SIGN" in log
    # the same file without strict_called (an old global_fdr call): E562, no fallback to the strict filter
    old = c.drop(columns=["strict_called"])
    old.to_csv(f"{d}/old.tsv.gz", sep="\t", index=False, compression="gzip")
    rc, log = run_r_rule("x", f"{d}/t", "reader2", {}, [f"{d}/dummy3"], {}, src=f"""
source(file.path(snakemake@scriptdir, "cleo_common.R")); source(file.path(snakemake@scriptdir, "compare_lib.R"))
r <- read_called("{d}/old.tsv.gz", "fdr0.15", "consensus")
""")
    assert rc != 0 and "CLEO-E562" in log and "no strict_called" in log
