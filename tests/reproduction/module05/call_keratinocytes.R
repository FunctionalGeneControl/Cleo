# Network CALLING on a run_keratinocytes.R output folder: runs the REAL call_network.R (through run_step.R)
# on every keratinocyte network (fused KerS1, KerS2, average, consensus; single-sample KerS1, KerS2), in both modes:
#   local_p    (P > 0.5, 0.8, 0.9): must give the reference networks (the counts compare_reference.R checks + the
#              reference single-sample P > 0.5 counts) -> CALLING local_p: ALL CHECKS MATCH
#   global_fdr (estimated network FDR = mean lfdr <= 0.15): the drift of the new default, per network
#              (edges, strict edges, realised FDR, realised strict FDR).
# Usage: Rscript call_keratinocytes.R <work_dir>      (after run_keratinocytes.R + compare_reference.R)
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(trailingOnly = TRUE); W <- normalizePath(a[1]); R <- file.path(W, "results")
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
SCR <- normalizePath(file.path(here, "..", "..", "..", "workflow", "scripts", "05_cleo"))
smps <- c("KerS1", "KerS2")
spec <- function(net) {
  if (net %in% c("average", "consensus"))
    return(list(kind = net, pcor_col = "pcor_average", p_col = paste0("p_nonnull_", net), p_raw_col = paste0("p_nonnull_", net, "_raw"),
                members = as.list(smps), floor = TRUE, summary_network = net))
  s <- sub("^(fused|single)_", "", net)
  if (startsWith(net, "fused_")) return(list(kind = "sample", pcor_col = paste0("pcor_", s), p_col = paste0("p_nonnull_", s),
                                             p_raw_col = paste0("p_nonnull_", s), members = list(), floor = FALSE, summary_network = s))
  list(kind = "sample", pcor_col = "pcor", p_col = "p_nonnull", p_raw_col = "p_nonnull", members = list(), floor = FALSE, summary_network = s)
}
src_dir <- function(net) if (startsWith(net, "single_")) file.path(R, "sample_network", sub("^single_", "", net)) else R
nets <- c(paste0("fused_", smps), "average", "consensus", paste0("single_", smps))
calls <- list(list(id = "fdr0.15", mode = "global_fdr", thr = 0.15), list(id = "p0.5", mode = "local_p", thr = 0.5),
              list(id = "p0.8", mode = "local_p", thr = 0.8), list(id = "p0.9", mode = "local_p", thr = 0.9))
rows <- list()
for (cl in calls) for (net in nets) {
  O <- file.path(W, "called", cl$id, net)
  sp <- list(script = file.path(SCR, "call_network.R"),
             input = list(edges = file.path(src_dir(net), "edges.tsv.gz"), summary = file.path(src_dir(net), "network_summary.tsv"),
                          features = file.path(W, "inputs", "selected_features.tsv"), prior = file.path(R, "prior_edges.tsv"),
                          strength = file.path(R, "prior_strength.yaml")),
             output = list(edges = file.path(O, "called_edges.tsv.gz"), pagerank = file.path(O, "pagerank.tsv"), summary = file.path(O, "summary.tsv")),
             params = list(spec = spec(net), mode = cl$mode, threshold = cl$thr, consensus_min_samples = "all", lfdr_cut = 0.5,
                           safety_margin = 0.9, damping = 0.85),
             wildcards = list(group = "Healthy", prior = "real", call = cl$id, network = net),
             log = list(file.path(W, "logs", "called", paste0(cl$id, "_", net, ".log"))), rule = "cleo_call_network")
  f <- tempfile(fileext = ".rds"); saveRDS(sp, f)
  rc <- system2("Rscript", c(file.path(here, "run_step.R"), f))
  if (rc != 0) { cat(tail(readLines(sp$log[[1]]), 25), sep = "\n"); stop("calling failed: ", cl$id, " ", net) }
  rows[[length(rows) + 1]] <- fread(sp$output$summary)
}
S <- rbindlist(rows)
fwrite(S, file.path(W, "calling_summary_all.tsv"), sep = "\t")
# ---- local_p = the reference networks ------------------------------------------------------------------------------
ref <- rbind(data.table(network = c("fused_KerS1", "fused_KerS2", "average", "consensus", "single_KerS1", "single_KerS2"),
                        call = "p0.9", ref = c(561, 544, 523, 528, 575, 446)),
             data.table(network = c("single_KerS1", "single_KerS2"), call = "p0.5", ref = c(2189, 1507)))
chk <- merge(ref, S[, .(network, call, ours = n_called)], by = c("network", "call"))
chk[, match := ours == ref]
cat("\nCALLING local_p vs the 30 Sep 2026 keratinocyte reference:\n"); print(chk, row.names = FALSE)
cat(if (all(chk$match) && nrow(chk) == nrow(ref)) "\nCALLING local_p: ALL CHECKS MATCH\n" else "\nCALLING local_p: MISMATCHES ABOVE\n")
# ---- drift of the new default --------------------------------------------------------------------------------------
dr <- dcast(S, network ~ call, value.var = "n_called")
st <- dcast(S, network ~ call, value.var = "n_strict"); setnames(st, setdiff(names(st), "network"), paste0("strict_", setdiff(names(st), "network")))
fd <- S[call == "fdr0.15", .(network, eta0, realised_fdr, max_qval, realised_fdr_strict, min_abs_pcor)]
fs <- S[call %in% c("p0.5", "p0.9"), .(network, call, realised_fdr_strict)]
fs <- dcast(fs, network ~ call, value.var = "realised_fdr_strict"); setnames(fs, c("p0.5", "p0.9"), c("strictFDR_p0.5", "strictFDR_p0.9"))
out <- Reduce(function(x, y) merge(x, y, by = "network"), list(dr, st, fd, fs))
cat("\nDRIFT global_fdr (mean lfdr <= 0.15) vs local_p (P > 0.5 / 0.9), keratinocytes Healthy / real:\n"); print(out, digits = 4)
fwrite(out, file.path(W, "calling_drift.tsv"), sep = "\t")
