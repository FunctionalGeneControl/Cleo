# Shared helpers for module 05 (Cleo fit). Sourced by every 05 script:
#   source(file.path(snakemake@scriptdir, "cleo_common.R"))
# One implementation of the target, folds, CV loss, local FDR and safety rule, so calibration, ridge, fusion and
# networks can never drift apart (in the old code each script carried its own copy).
# Ported from: Skin workflow/scripts/R2R/eGRN/fit/{ridge_cv,fusion_cv,fusion_networks,ridge_network}.R and
#              lambda_calibration/priorCalibration.R.

suppressPackageStartupMessages({
  library(rags2ridges); library(fdrtool); library(data.table); library(yaml)
})
source(file.path(snakemake@scriptdir, "..", "common", "cleo_errors.R"))
source(file.path(snakemake@scriptdir, "..", "common", "cleo_log.R"))
source(file.path(snakemake@scriptdir, "..", "common", "cleo_tables.R"))   # tables that may have 0 rows
# rags2ridges must be the pinned 2.2.9 from the cleo env (not an older copy in a personal R library)
if (as.character(packageVersion("rags2ridges")) != "2.2.9")
  cleo_fail("E505", sprintf("rags2ridges %s loaded from %s (2.2.9 needed)", as.character(packageVersion("rags2ridges")),
                            dirname(dirname(system.file(package = "rags2ridges")))))

# ---- logging: everything (stdout + messages) goes to the rule's log file ----------------------------------------
cleo_open_log <- function(sm) {
  con <- file(sm@log[[1]], open = "wt")
  sink(con); sink(con, type = "message")
  cleo_log_start(sm)
  cat(sprintf("PARAM  rags2ridges version: %s | fdrtool version: %s\n",
              as.character(packageVersion("rags2ridges")), as.character(packageVersion("fdrtool"))))
  invisible(con)
}

# ---- data --------------------------------------------------------------------------------------------------------
# Feature matrix = metacells x features, centred + scaled (parquet; first column "metacell").
# NO dummy columns and no silent column dropping: a missing / NA / constant feature is an error (E501).
read_feature_matrix <- function(path, features = NULL, label = basename(path)) {
  d <- as.data.frame(arrow::read_parquet(path))
  if (!"metacell" %in% names(d)) cleo_fail("E501", sprintf("%s: first column must be 'metacell'", label))
  Y <- as.matrix(d[, setdiff(names(d), "metacell"), drop = FALSE]); rownames(Y) <- d$metacell
  if (!is.null(features)) {
    miss <- setdiff(features, colnames(Y))
    if (length(miss)) cleo_fail("E501", sprintf("%s: %d selected features absent: %s", label, length(miss), paste(head(miss, 10), collapse = ", ")))
    Y <- Y[, features, drop = FALSE]
  }
  bad_na <- colnames(Y)[colSums(is.na(Y)) > 0]
  sds <- apply(Y, 2, sd); bad_sd <- colnames(Y)[!is.finite(sds) | sds < 1e-8]
  if (length(bad_na) || length(bad_sd))
    cleo_fail("E501", sprintf("%s: NA in %d features (%s); constant in %d features (%s)", label,
                              length(bad_na), paste(head(bad_na, 5), collapse = ", "),
                              length(bad_sd), paste(head(bad_sd, 5), collapse = ", ")))
  Y
}

# Any tab-separated table, plain or .gz, WITHOUT fread()'s .gz route (that needs the R.utils package, which the conda
# envs do not have; found while porting: it worked on the laptop only because R.utils is installed there).
# A table written EMPTY by cleo_write_table (first line "# CLEO: this step ran; 0 rows passed (...)") is read as 0 rows.
read_tsv_any <- function(path) {
  if (grepl("\\.gz$", path)) cleo_read_table(path, sep = "\t")
  else if (cleo_table_skip(path)) fread(path, sep = "\t", skip = 1L)
  else fread(path, sep = "\t")
}

# Prior edge list (tsv: node_1, node_2, ...) -> symmetric 0/1 adjacency on `feats` (duplicates collapse, as simplify()).
read_prior_adjacency <- function(path, feats) {
  pn <- read_tsv_any(path)
  if (!all(c("node_1", "node_2") %in% names(pn))) cleo_fail("E501", sprintf("%s: needs columns node_1, node_2", path))
  pn <- pn[node_1 %in% feats & node_2 %in% feats & node_1 != node_2]
  A <- matrix(0, length(feats), length(feats), dimnames = list(feats, feats))
  if (nrow(pn)) { A[cbind(pn$node_1, pn$node_2)] <- 1; A[cbind(pn$node_2, pn$node_1)] <- 1 }
  diag(A) <- 0
  A
}

# ---- target ------------------------------------------------------------------------------------------------------
# Q = a * L + b * I with L the prior graph Laplacian and b = 1 - a (the user's blend). A prior edge's built-in
# partial correlation is then <= a, i.e. "a" is directly interpretable (old: ridge_cv.R:28-57).
make_target <- function(A, a, b = 1 - a) a * (diag(rowSums(A)) - A) + b * diag(nrow(A))

# Strength file written by cleo_choose_prior_strength (yaml). target_type: prior | identity | daie
read_strength <- function(path) {
  s <- yaml::read_yaml(path)
  if (is.null(s$a) || is.null(s$target_type)) cleo_fail("E510", sprintf("%s: malformed prior_strength.yaml", path))
  s
}
target_for <- function(strength, A, S = NULL) {
  switch(strength$target_type,
         prior    = make_target(A, as.numeric(strength$a), as.numeric(strength$b)),
         identity = diag(nrow(A)),
         daie     = { stopifnot(!is.null(S)); default.target(S, type = "DAIE") },
         cleo_fail("E510", paste("unknown target_type", strength$target_type)))
}

# ---- CV folds: identical construction everywhere (seed 42; CONVENTIONS.md §7; old ridge_cv.R:98-100) ---------------
make_folds <- function(n, k, seed = 42) {
  set.seed(seed)
  fid <- rep(seq_len(k), ceiling(n / k))[seq_len(n)]
  split(sample(seq_len(n)), fid)
}
fold_of_row <- function(folds, n) { f <- integer(n); for (i in seq_along(folds)) f[folds[[i]]] <- i; stopifnot(all(f > 0)); f }

# ---- fits, loss --------------------------------------------------------------------------------------------------
# A failed fit returns NULL; callers COUNT failures and report them (the old code silently scored them 1e15 / NA).
fit_ridge <- function(S, lambda, Q) tryCatch(ridgeP(S, lambda = lambda, target = Q, type = "Alt"), error = function(e) NULL)
neg_loglik <- function(P, S_test) -as.numeric(determinant(P, logarithm = TRUE)$modulus) + sum(S_test * P)

# CV curve over a lambda grid for one target. Returns folds x lambdas NLL (NA = failed fit) + failure accounting.
# A lambda with ANY failed fold is excluded from the choice (same selection as the old code, where a failed fold
# made the mean NA [priorCalibration.R:95-100] or 1e15 [ridge_cv.R:75-80]) but it is now counted and logged.
cv_curve <- function(Y, folds, lam_grid, Q) {
  S_tr <- lapply(folds, function(te) covML(Y[-te, , drop = FALSE]))
  S_te <- lapply(folds, function(te) crossprod(Y[te, , drop = FALSE]) / length(te))
  m <- sapply(lam_grid, function(lam) mapply(function(Str, Ste) {
    P <- fit_ridge(Str, lam, Q); if (is.null(P)) NA_real_ else neg_loglik(P, Ste)
  }, S_tr, S_te))
  if (is.null(dim(m))) m <- matrix(m, nrow = length(folds))
  ok <- colSums(is.na(m)) == 0
  list(nll = m, ok = ok, n_failed_fits = sum(is.na(m)), n_lambda_excluded = sum(!ok),
       mean = ifelse(ok, colMeans(m), NA_real_),
       se = ifelse(ok, apply(m, 2, sd) / sqrt(nrow(m)), NA_real_))
}
report_failures <- function(cv, label) {
  cleo_log_count(paste0(label, ": failed fits (lambda x fold)"), n = sprintf("%d of %d", cv$n_failed_fits, length(cv$nll)))
  cleo_log_count(paste0(label, ": lambda values excluded (>= 1 failed fold)"), n = cv$n_lambda_excluded)
  if (all(!cv$ok)) cleo_fail("E502", sprintf("%s: every lambda had failed fits", label))
}

# ---- partial correlations, local FDR, safety ---------------------------------------------------------------------
to_pcor <- function(P) { m <- -cov2cor(P); diag(m) <- 1; m }
# empirical-null local FDR = rags2ridges::sparsify(threshold = "localFDR"); returns P(non-null) = 1 - lfdr
p_nonnull <- function(w) { fd <- fdrtool(w, statistic = "correlation", plot = FALSE, verbose = FALSE)
                           list(p = 1 - fd$lfdr, eta0 = unname(fd$param[1, "eta0"])) }
# largest partial correlation the TARGET alone implies on a prior edge (0 if no prior / a = 0)
builtin_prior_pcor <- function(Q, A) { up <- upper.tri(A) & A > 0; if (!any(up)) return(0); max(abs((-cov2cor(Q))[up])) }
# the calibration's safety rule (both safety modes): a is SAFE if the built-in prior pcor < margin x edge cut (strict;
# edge cut Inf = nothing called / kept -> safe)
calib_safe <- function(bi, margin, edge_cut) bi < margin * edge_cut

# ---- consensus k (config cleo.consensus_min_samples) -------------------------------------------------------------
# "all" = every sample of the group; "majority" = STRICTLY more than half (G %/% 2 + 1: 5 -> 3, 6 -> 4, 8 -> 5, 2 -> 2,
# 1 -> 1); or a whole number k. One implementation for cleo_build_network (local_p consensus) and the
# calling step (global_fdr consensus), so both always use the same k. Invalid, or k > G: E504.
# NULL (key unset / YAML null) is a config error (E504), never a silent "all": the schema
# default fills an absent key, so NULL here means the value was explicitly emptied.
consensus_k <- function(spec, G, group) {
  if (is.null(spec) || length(unlist(spec)) == 0)
    cleo_fail("E504", sprintf("cleo.consensus_min_samples is not set (null) for group '%s'", group))
  cm <- as.character(unlist(spec))
  if (length(cm) != 1) cleo_fail("E504", sprintf("cleo.consensus_min_samples = '%s'", paste(cm, collapse = ", ")))
  k <- if (identical(cm, "all")) G else if (identical(cm, "majority")) G %/% 2L + 1L
       else if (grepl("^[0-9]+$", cm)) as.integer(cm) else NA_integer_
  if (is.na(k) || k < 1) cleo_fail("E504", sprintf("cleo.consensus_min_samples = '%s'", cm))
  if (k > G) cleo_fail("E504", sprintf("cleo.consensus_min_samples = %d but group '%s' has %d sample(s)", k, group, G))
  list(k = as.integer(k), spec = cm)
}
