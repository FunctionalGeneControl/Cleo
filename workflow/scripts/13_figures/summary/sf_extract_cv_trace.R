# Summary figure helper (lambda_F selection): dump the fusion optimiser's saved evaluation trace (fusion_fit.rds $cv_trace,
# written by module 05 fit_fusion.R) and what the FINAL fit used (lambda matrix, strength$a) for every fused group, to
# <out>/fusion_cv_trace.tsv. Read-only. A 1-sample group has no fusion fit and is skipped (it has no fusion folder).
# Snakemake: params root, groups (fused group ids), arm; output[0] = the TSV.  Command line:
#   Rscript sf_extract_cv_trace.R --root <network root> --arm real --out <dir> --groups g1,g2[,...]
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
suppressPackageStartupMessages(library(data.table))
fail <- function(code, detail) {
  msg <- c(E590 = "A file a summary figure needs does not exist (module 13 summary figures).",
           E591 = "A table a summary figure reads lacks a column, or the run's tables disagree with each other.",
           E592 = "The figures.summary settings are not usable.")[[code]]
  if (code == "E591") detail <- paste(detail, "-- the run's tables disagree (files from different runs?): rerun the module that writes them")
  message(sprintf("\n[CLEO-%s] %s\n  Detail : %s\n", code, msg, detail)); quit(status = 1)
}
if (exists("snakemake")) {
  if (length(snakemake@log)) { lf <- file(snakemake@log[[1]], open = "wt"); sink(lf); sink(lf, type = "message") }
  root <- snakemake@params[["root"]]; arm <- snakemake@params[["arm"]]; groups <- unlist(snakemake@params[["groups"]])
  out_file <- snakemake@output[[1]]
} else {
  a <- commandArgs(trailingOnly = TRUE); get <- function(k) { i <- match(k, a); if (is.na(i)) fail("E592", paste("missing argument", k)); a[i + 1] }
  root <- path.expand(get("--root")); arm <- get("--arm"); groups <- strsplit(get("--groups"), ",")[[1]]
  dir.create(path.expand(get("--out")), showWarnings = FALSE, recursive = TRUE)
  out_file <- file.path(path.expand(get("--out")), "fusion_cv_trace.tsv")
}
out <- rbindlist(lapply(groups, function(g) {
  p <- file.path(root, "group", g, arm, "fusion", "fusion_fit.rds")
  if (!file.exists(p)) fail("E590", p)
  f <- readRDS(p)
  for (k in c("cv_trace", "lambda", "lambda_fusion", "cv.loss", "samples", "lambda_ridge", "strength"))
    if (is.null(f[[k]])) fail("E591", sprintf("%s has no $%s (fitted by an older Cleo version?)", p, k))
  tr <- as.data.table(f$cv_trace)
  if (!nrow(tr) || any(tr$failed)) fail("E591", sprintf("%s: empty trace or failed evaluations", p))
  L <- f$lambda; off <- L[row(L) != col(L)]
  if (max(abs(off / f$lambda_fusion - 1)) >= 1e-12) fail("E591", sprintf("%s: off-diagonal != lambda_fusion", p))
  if (!identical(names(f$lambda_ridge), f$samples) || max(abs(diag(L) / f$lambda_ridge - 1)) >= 1e-12)
    fail("E591", sprintf("%s: diagonal != lambda_ridge", p))
  tr[, `:=`(group = g, chosen_lambda_fusion = f$lambda_fusion, chosen_cv_loss = f$cv.loss,
            samples = paste(f$samples, collapse = ","), offdiag_lambda_in_final_fit = off[1],
            diag_lambda_in_final_fit = paste(sprintf("%.10g", diag(L)), collapse = ","),
            a_in_final_fit = f$strength$a, prior_in_final_fit = f$strength$prior)]
  tr
}))
fwrite(out[, .(group, iter, lambda_fusion, cv_loss, failed, chosen_lambda_fusion, chosen_cv_loss, offdiag_lambda_in_final_fit,
               diag_lambda_in_final_fit, a_in_final_fit, prior_in_final_fit, samples)], out_file, sep = "\t")
cat(sprintf("OUTPUT %s: %d evaluations, %d groups\n", out_file, nrow(out), length(groups)))
