# LOCAL functional test of the N-sample generalisation (NOT a reproduction):
#   (1) a 3-sample group: KerS1, KerS2 + "KerS3_SYNTHETIC" simulated from their pooled correlation matrix
#   (2) a single-sample group (KerS1 alone) -> ridge-only network path
# Uses reduced grids for speed (stated in the output). Usage: Rscript run_nsample.R <work_dir> <eg_diag_dir> <prior_rds>
suppressPackageStartupMessages({ library(data.table); library(arrow); library(MASS) })
a <- commandArgs(trailingOnly = TRUE); W <- normalizePath(a[1], mustWork = FALSE); IN <- a[2]; PRIOR <- a[3]
dir.create(W, recursive = TRUE, showWarnings = FALSE)
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
SCR <- normalizePath(file.path(here, "..", "..", "..", "workflow", "scripts", "05_cleo"))
cfg <- list(a_grid = list(0, 0.01, 0.025), k_fold = 10, lfdr_cut = 0.5, safety_margin = 0.9, safety_mode = "lfdr",
            lambda_grid = list(min = 0.001, max = 1e10, n = 40), lambda_fusion_range = list(min = 1, max = 1e4),
            maxit = 200, p_cuts = list(0.5, 0.9))
cat("NOTE: reduced grids (3 a values, 40 lambdas, fusion maxit 200) - functional test only\n")
step <- function(script, input, output, params = list(), wildcards = list(), rule = script) {
  spec <- list(script = file.path(SCR, paste0(script, ".R")), input = input, output = output, params = params,
               wildcards = wildcards, log = list(file.path(W, "logs", paste0(rule, ".log"))), rule = rule)
  f <- tempfile(fileext = ".rds"); saveRDS(spec, f)
  t0 <- Sys.time(); rc <- system2("Rscript", c(file.path(here, "run_step.R"), f))
  cat(sprintf("[%s] %s (%.1f min)\n", if (rc == 0) "ok" else "FAILED", rule, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  if (rc != 0) { cat(tail(readLines(spec$log[[1]]), 25), sep = "\n"); stop("step failed: ", rule) }
}
D <- file.path(W, "inputs"); dir.create(D, showWarnings = FALSE)
sf <- fread(file.path(IN, "selected_features.csv")); sf[type == "Enhancer_new", type := "Enhancer"]
fwrite(sf, file.path(D, "selected_features.tsv"), sep = "\t")
mats <- list()
for (s in c("KerS1", "KerS2")) {
  m <- as.matrix(read.csv(file.path(IN, paste0(s, "_centred_matrix.csv")), row.names = 1, check.names = FALSE))
  colnames(m) <- gsub(".", "-", colnames(m), fixed = TRUE); mats[[s]] <- m
}
set.seed(7)
R0 <- (cor(mats$KerS1) + cor(mats$KerS2)) / 2
Y3 <- scale(mvrnorm(150, rep(0, ncol(R0)), R0)); colnames(Y3) <- colnames(R0); rownames(Y3) <- paste0("SYN_", 1:150)
mats[["KerS3_SYNTHETIC"]] <- Y3
for (s in names(mats)) write_parquet(cbind(data.frame(metacell = rownames(mats[[s]])), as.data.frame(mats[[s]])),
                                     file.path(D, paste0(s, ".feature_matrix.parquet")))
pn <- as.data.frame(readRDS(PRIOR)); fwrite(pn[, c("node_1", "node_2", "method")], file.path(D, "prior_network.data.tsv.gz"), sep = "\t")
mat <- function(s) file.path(D, paste0(s, ".feature_matrix.parquet"))
run_group <- function(G, smps) {
  R <- file.path(W, "results", G); dir.create(R, recursive = TRUE, showWarnings = FALSE); pe <- file.path(W, "results", "prior_edges.tsv")
  for (s in smps) step("calibrate_prior", list(matrix = mat(s), prior = pe), list(file.path(R, paste0(s, ".calibration.tsv"))),
                       cfg[c("a_grid", "k_fold", "lfdr_cut", "safety_margin", "safety_mode", "lambda_grid")], list(group = G, prior = "real", sample = s),
                       rule = paste0(G, "_calibrate_", s))
  step("choose_prior_strength", list(tables = as.list(file.path(R, paste0(smps, ".calibration.tsv")))),
       list(strength = file.path(R, "prior_strength.yaml"), summary = file.path(R, "calibration_summary.tsv")),
       list(choice_rule = "best"), list(group = G, prior = "real"), rule = paste0(G, "_choose"))
  for (s in smps) step("tune_ridge", list(matrix = mat(s), prior = pe, strength = file.path(R, "prior_strength.yaml")),
                       list(lam = file.path(R, paste0(s, ".ridge.tsv")), folds = file.path(R, paste0(s, ".folds.tsv"))),
                       cfg[c("k_fold", "lambda_grid")], list(group = G, prior = "real", sample = s), rule = paste0(G, "_ridge_", s))
  fit <- list()
  if (length(smps) >= 2) {
    step("fit_fusion", list(matrices = as.list(sapply(smps, mat)), ridge = as.list(file.path(R, paste0(smps, ".ridge.tsv"))),
                            folds = as.list(file.path(R, paste0(smps, ".folds.tsv"))), prior = pe, strength = file.path(R, "prior_strength.yaml")),
         list(fit = file.path(R, "fusion_fit.rds"), cv = file.path(R, "fusion_cv.tsv"), cv_per_sample = file.path(R, "fusion_cv_per_sample.tsv")),   # as the rule
         c(cfg[c("lambda_fusion_range", "maxit")], list(samples = as.list(smps))), list(group = G, prior = "real"), rule = paste0(G, "_fusion"))
    fit <- file.path(R, "fusion_fit.rds")
  }
  step("build_network", list(fit = fit, matrices = as.list(sapply(smps, mat)), ridge = as.list(file.path(R, paste0(smps, ".ridge.tsv"))),
                             prior = pe, strength = file.path(R, "prior_strength.yaml"), features = file.path(D, "selected_features.tsv")),
       list(edges = file.path(R, "edges.tsv.gz"), summary = file.path(R, "network_summary.tsv"), graph = file.path(R, "network.graphml")),
       list(p_cuts = cfg$p_cuts, samples = as.list(smps)), list(group = G, prior = "real"), rule = paste0(G, "_network"))
  if (length(smps) >= 2)
    step("replicate_edges", list(matrices = as.list(sapply(smps, mat)), ridge = as.list(file.path(R, paste0(smps, ".ridge.tsv"))),
                                 prior = pe, strength = file.path(R, "prior_strength.yaml")),
         list(table = file.path(R, "replication.tsv"), ridge_edges = file.path(R, "ridge_edges.tsv.gz")),
         list(p_cuts = cfg$p_cuts, samples = as.list(smps)), list(group = G, prior = "real"), rule = paste0(G, "_replicate"))
}
step("prepare_real_prior", list(prior = file.path(D, "prior_network.data.tsv.gz"), features = file.path(D, "selected_features.tsv")),
     list(file.path(W, "results", "prior_edges.tsv")), rule = "prepare_real_prior")
run_group("ThreeSamples", c("KerS1", "KerS2", "KerS3_SYNTHETIC"))
run_group("OneSample", c("KerS1"))
cat("ALL N-SAMPLE TESTS DONE\n")
