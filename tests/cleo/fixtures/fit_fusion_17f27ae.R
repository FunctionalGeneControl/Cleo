# cleo_fit_fusion — fused ridge across ALL samples of a group (any number >= 2).
# Penalty matrix Lambda (G x G for G samples): diagonal = each sample's own ridge lambda (lambda_min x n_g, because
# ridgeP.fused weights by sample size and ridgeP does not), off-diagonal = ONE shared fusion penalty, chosen by k-fold
# CV on the SAME folds as the ridge tuning (fold ids read from tune_ridge). Larger fusion = networks pulled together.
# Port of: Skin fit/fusion_cv.R (lines 24-171); the CV loss, optimiser and final fit are unchanged, but:
#   * G samples instead of the hard-coded KerS1/KerS2 (fusion_cv.R:12-18, 74-76, 165-170) — for G = 2 it is the same
#     computation in the same order
#   * no dummy columns / no NA-column removal (fusion_cv.R:26-46) -> E501
#   * the k CV folds can run in parallel (FS-9, cleo.fusion.threads; identical results, see below)
#   * failed fused fits during CV are COUNTED and LOGGED; if the chosen penalty itself had a failure the run stops
#     (E502). (old: silently returned 1e15, fusion_cv.R:107-112)
source(file.path(snakemake@scriptdir, "cleo_common.R"))
sm <- snakemake; cleo_open_log(sm)
p <- sm@params
smps <- unlist(sm@params$samples)
G <- length(smps)
if (G < 2) cleo_fail("E502", "fusion needs >= 2 samples (single-sample groups use the ridge-only network)")

mats <- setNames(unlist(sm@input$matrices), smps)
Ylist <- lapply(smps, function(s) read_feature_matrix(mats[[s]], label = s)); names(Ylist) <- smps
feats <- colnames(Ylist[[1]])
for (s in smps) if (!identical(colnames(Ylist[[s]]), feats))
  cleo_fail("E501", sprintf("feature order differs between %s and %s", smps[1], s))
A <- read_prior_adjacency(sm@input$prior, feats)
st <- read_strength(sm@input$strength)
if (st$target_type == "daie") {
  Qlist <- lapply(Ylist, function(Y) default.target(covML(Y), type = "DAIE"))
} else {
  Q <- target_for(st, A); Qlist <- replicate(G, Q, simplify = FALSE)
}
cat(sprintf("Target: %s | a = %g | b = %g\n", st$target_type, as.numeric(st$a), as.numeric(st$b)))

lam_tbl <- lapply(unlist(sm@input$ridge), fread, sep = "\t")
lam_raw <- setNames(sapply(lam_tbl, function(d) d$lambda_min[1]), sapply(lam_tbl, function(d) d$sample[1]))[smps]
fold_tbl <- lapply(unlist(sm@input$folds), fread, sep = "\t"); names(fold_tbl) <- smps
parts <- lapply(smps, function(s) {
  f <- fold_tbl[[s]]
  if (!identical(f$metacell, rownames(Ylist[[s]]))) cleo_fail("E502", sprintf("%s: fold file does not match the matrix rows", s))
  f$fold_id
}); names(parts) <- smps
ns <- sapply(Ylist, nrow)
lambda_ridge <- ns * lam_raw                                 # n_g scaling (old fusion_cv.R:79-83)
k <- max(sapply(parts, max))
if (!all(sapply(parts, function(f) length(unique(f)) == k))) cleo_fail("E502", "samples have different numbers of folds")
cat("Ridge lambdas (raw -> n_g-scaled):\n"); print(rbind(raw = lam_raw, scaled = lambda_ridge))

# FS-9 (20 Oct 2026): the k CV folds of one evaluation can be fitted in PARALLEL (rule threads = cleo.fusion.threads).
# Each fold is the same computation as before and the k x G losses are summed in the same order, so the result is
# identical (review L5: bit-identical per fold and in the sum; optimize() itself stays sequential). Workers are FRESH
# R processes (PSOCK) started with one BLAS / OpenMP thread each (env vars set before they start), so a multithreaded
# BLAS can neither oversubscribe the CPUs nor change the arithmetic between workers.
make_fold_loss <- function(Ylist, parts, Qlist, maxit, G, neg_loglik) {
  force(Ylist); force(parts); force(Qlist); force(maxit); force(G); force(neg_loglik)   # values travel to the workers
  function(i, lambda_mat) {                                  # old .kfcvl_stable (fusion_cv.R:99-123), one fold
    Ytr <- mapply(function(x, ind) x[ind != i, , drop = FALSE], Ylist, parts, SIMPLIFY = FALSE)
    Pl <- tryCatch(rags2ridges::ridgeP.fused(Slist = lapply(Ytr, rags2ridges::covML), ns = sapply(Ytr, nrow), Tlist = Qlist,
                                             lambda = lambda_mat, maxit = maxit, verbose = FALSE),
                   error = function(e) NULL)
    if (is.null(Pl)) return(NULL)
    vapply(seq_len(G), function(g) {
      Yte <- Ylist[[g]][parts[[g]] == i, , drop = FALSE]
      nrow(Yte) * neg_loglik(Pl[[g]], crossprod(Yte) / nrow(Yte))
    }, numeric(1))
  }
}
fold_loss <- make_fold_loss(Ylist, parts, Qlist, as.integer(p$maxit), G, neg_loglik)
n_threads <- tryCatch(as.integer(sm@threads), error = function(e) 1L)
n_workers <- max(1L, min(n_threads, k))
cl <- NULL
if (n_workers > 1) {
  Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1")
  cl <- parallel::makeCluster(n_workers, type = "PSOCK")
  invisible(parallel::clusterEvalQ(cl, suppressPackageStartupMessages(library(rags2ridges))))
}
cat(sprintf("CV folds fitted in parallel: %d worker(s) for %d folds (rule threads %d)\n", n_workers, k, n_threads))

n_fail <- 0L; iter <- 0L; trace <- list()
cv_loss <- function(lambda_mat) {
  res <- if (is.null(cl)) lapply(seq_len(k), fold_loss, lambda_mat = lambda_mat)
         else parallel::parLapply(cl, seq_len(k), fold_loss, lambda_mat = lambda_mat)
  if (any(vapply(res, is.null, logical(1)))) return(NA_real_)
  sum(do.call(rbind, res))                                   # k x G, summed as the old slh matrix
}
objective <- function(log_lf) {
  iter <<- iter + 1L
  lm <- matrix(exp(log_lf), G, G); diag(lm) <- lambda_ridge
  loss <- cv_loss(lm)
  failed <- is.na(loss)
  if (failed) { n_fail <<- n_fail + 1L; loss <- 1e15 }       # optimize() needs a number; the failure is counted
  trace[[iter]] <<- data.frame(iter = iter, lambda_fusion = exp(log_lf), cv_loss = loss, failed = failed)
  cat(sprintf("  iter %3d: lambda_fusion = %12.4f  loss = %.4f%s\n", iter, exp(log_lf), loss, if (failed) "  [FAILED FIT]" else ""))
  loss
}
lr <- p$lambda_fusion_range
t0 <- Sys.time()
opt <- optimize(objective, interval = c(log(as.numeric(lr$min)), log(as.numeric(lr$max))))
if (!is.null(cl)) parallel::stopCluster(cl)          # the final fit below is one fit (not parallel)
lf <- exp(opt$minimum)
cleo_log_count("fusion CV evaluations with a failed fit", n = sprintf("%d of %d", n_fail, iter))
if (opt$objective >= 1e15) cleo_fail("E502", "the chosen fusion penalty had failed fits")
if (lf > 0.99 * as.numeric(lr$max) || lf < 1.01 * as.numeric(lr$min))
  cat("WARNING: the fusion penalty is at the edge of cleo.fusion.lambda_range; consider widening it.\n")
lam_final <- matrix(lf, G, G, dimnames = list(smps, smps)); diag(lam_final) <- lambda_ridge
Pl <- ridgeP.fused(Slist = lapply(Ylist, covML), ns = ns, Tlist = Qlist, lambda = lam_final, maxit = as.integer(p$maxit))
names(Pl) <- smps
cat(sprintf("lambda_fusion = %.4f | CV loss = %.4f | %d evaluations | %.1f min\n", lf, opt$objective, iter,
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))
saveRDS(list(Plist = Pl, lambda = lam_final, lambda_ridge = lambda_ridge, lambda_fusion = lf,
             cv.loss = opt$objective, samples = smps, features = feats, strength = st, cv_trace = rbindlist(trace)), sm@output$fit)
fwrite(data.table(sample = smps, lambda_ridge_raw = lam_raw, lambda_ridge_scaled = lambda_ridge,
                  lambda_fusion = lf, cv_loss = opt$objective, n_evaluations = iter, n_failed_evaluations = n_fail),
       sm@output$cv, sep = "\t")
cleo_log_done(sm)
