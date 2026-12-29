# Compares a run_keratinocytes.R output folder with the keratinocyte reference outputs.
# Usage: Rscript compare_reference.R <work_dir> <eg_diag_dir>   -> prints a table and writes <work_dir>/reproduction_report.tsv
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(trailingOnly = TRUE); R <- file.path(a[1], "results"); IN <- a[2]
key <- function(x, y) paste(pmin(x, y), pmax(x, y), sep = "|")
rows <- list(); add <- function(what, ours, ref, tol = 0) {
  ok <- if (is.numeric(ours) && is.numeric(ref)) abs(ours - ref) <= tol else identical(as.character(ours), as.character(ref))
  rows[[length(rows) + 1]] <<- data.table(check = what, ours = format(ours, digits = 6), reference = format(ref, digits = 6), match = ok)
}
st <- yaml::read_yaml(file.path(R, "prior_strength.yaml"))
add("prior pairs among features", nrow(fread(file.path(R, "prior_edges.tsv"))), 415)
add("prior strength a", st$a, 0.025)
add("mean paired dNLL vs no prior at a", round(st$paired_delta_mean, 3), -0.933, tol = 0.0005)
for (s in c("KerS1", "KerS2")) add(paste("ridge lambda_min", s), round(fread(file.path(R, paste0(s, ".ridge.tsv")))$lambda_min, 4),
                                   c(KerS1 = 1.0476, KerS2 = 3.5112)[[s]], tol = 1e-4)
re <- fread(file.path(R, "ridge_edges.tsv.gz"))
for (s in c("KerS1", "KerS2")) {
  ref <- fread(file.path(IN, paste0(s, "_Real_Perm1_all_edges.tsv")))
  m <- match(key(re$node_1, re$node_2), key(ref$node_1, ref$node_2))
  add(paste("ridge edges P>0.9", s), sum(re[[paste0("p_nonnull_", s)]] > 0.9), c(KerS1 = 575, KerS2 = 446)[[s]])
  add(paste("ridge edges P>0.5", s), sum(re[[paste0("p_nonnull_", s)]] > 0.5), c(KerS1 = 2189, KerS2 = 1507)[[s]])
  add(paste("max |pcor - reference|, ridge", s), signif(max(abs(re[[paste0("pcor_", s)]] - ref$pcor[m])), 3), 0, tol = 1e-8)
}
rep <- fread(file.path(R, "replication.tsv"))
# replication reads the called networks (column call + edge_set); local_p p0.9 = P > 0.9 (older runs: cut)
add("replicated same-sign edges P>0.9", if ("call" %in% names(rep)) rep[call == "p0.9" & edge_set == "full"]$same_sign else rep[cut == 0.9]$same_sign, 104)
fc <- fread(file.path(R, "fusion_cv.tsv")); add("fusion lambda", round(fc$lambda_fusion[1]), 9924, tol = 1)
ed <- fread(file.path(R, "edges.tsv.gz")); rf <- fread(file.path(IN, "Real_Perm1_fused_all_edges.tsv"))
m <- match(key(ed$node_1, ed$node_2), key(rf$node_1, rf$node_2))
for (n in c("KerS1", "KerS2", "average")) {
  add(paste("fused edges P>0.9", n), sum(ed[[paste0("p_nonnull_", n)]] > 0.9), c(KerS1 = 561, KerS2 = 544, average = 523)[[n]])
  add(paste("max |pcor - reference|, fused", n), signif(max(abs(ed[[paste0("pcor_", n)]] - rf[[paste0("pcor_", n)]][m])), 3), 0, tol = 1e-6)
}
add("fused consensus edges P>0.9", sum(ed$in_consensus), sum(rf$in_consensus))
out <- rbindlist(rows); print(out, row.names = FALSE)
fwrite(out, file.path(a[1], "reproduction_report.tsv"), sep = "\t")
cat(if (all(out$match)) "\nREPRODUCTION: ALL CHECKS MATCH\n" else "\nREPRODUCTION: MISMATCHES ABOVE\n")
