# cleo_fit_fusion — fused ridge across ALL samples of a group (any number >= 2).
# Penalty matrix Lambda (G x G for G samples): diagonal = each sample's own ridge lambda (lambda_min x n_g, because
# ridgeP.fused weights by sample size and ridgeP does not), off-diagonal = ONE shared fusion penalty, chosen by k-fold
# CV on the SAME folds as the ridge tuning (fold ids read from tune_ridge). Larger fusion = networks pulled together.
# Port of: Skin fit/fusion_cv.R (lines 24-171); the CV loss, optimiser and final fit are unchanged, but:
#   * G samples instead of the hard-coded KerS1/KerS2 (fusion_cv.R:12-18, 74-76, 165-170) — for G = 2 it is the same
#     computation in the same order
#   * no dummy columns / no NA-column removal (fusion_cv.R:26-46) -> E501
#   * the k CV folds can run in parallel (cleo.fusion.threads; identical results, see below)
#   * failed fused fits during CV are COUNTED and LOGGED; if the chosen penalty itself had a failure the run stops
#     (E502). (old: silently returned 1e15, fusion_cv.R:107-112)
#   * fusion_cv_per_sample.tsv: each donor's held-out loss per fold at the chosen penalty and at
#     lambda_fusion = 0, from extra evaluations AFTER the optimiser (the outputs above are unchanged; see below)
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

# the k CV folds of one evaluation can be fitted in PARALLEL (rule threads = cleo.fusion.threads).
# Each fold is the same computation as before and the k x G losses are summed in the same order, so the result is
# identical (bit-identical per fold and in the sum; optimize() itself stays sequential). Workers are FRESH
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
# PER-DONOR HELD-OUT FUSION GAIN (output cv_per_sample, made only when the rule declares it).
# Computed AFTER optimize() has finished, by
# separate extra fold evaluations with the SAME fold_loss (same folds, targets and ridge lambdas). Nothing else reads
# them, so the optimiser path, the chosen penalty, the final fit and fusion_fit.rds / fusion_cv.tsv are unchanged.
#   fused    : the k x G losses at the CHOSEN penalty = the matrix optimize() summed (their sum must equal the CV loss;
#              checked below);
#   no fusion: the same k x G losses at lambda_fusion = 0. With a zero off-diagonal, ridgeP.fused decouples into G
#              SEPARATE ridge fits: donor g's training fold is fitted alone at penalty lambda_ridge_scaled[g] / n_train
#              = lambda_min[g] x n_g / n_g,train (rags2ridges 2.2.9; equal to ridgeP to ~1e-16, tests/cleo/
#              test_fusion_gain.py). That is the lambda scaling the fused CV uses at every penalty, so the only
#              difference between the two losses is the fusion term. (It is not tune_ridge's own CV, whose training
#              folds use lambda_min unscaled.)
#   loss = n_test x held-out NLL of the donor's test fold (the terms the CV sums); gain = no fusion - fused
#   (> 0: fusion predicts the donor's held-out metacells better).
gain_tab <- NULL
if (!is.null(sm@output$cv_per_sample)) {
  lm_of <- function(lfus) { m <- matrix(lfus, G, G); diag(m) <- lambda_ridge; m }      # as objective() builds it
  fold_mat <- function(lambda_mat) {                         # k x G; a failed fold fit = an NA row
    res <- if (is.null(cl)) lapply(seq_len(k), fold_loss, lambda_mat = lambda_mat)
           else parallel::parLapply(cl, seq_len(k), fold_loss, lambda_mat = lambda_mat)
    do.call(rbind, lapply(res, function(r) if (is.null(r)) rep(NA_real_, G) else r))
  }
  L_fused <- fold_mat(lm_of(exp(opt$minimum)))
  L_none <- fold_mat(lm_of(0))
  sum_check <- if (anyNA(L_fused)) "not checked (a fused fold fit failed)" else
    if (identical(sum(L_fused), opt$objective)) "EXACT (bit-identical)" else
    if (abs(sum(L_fused) - opt$objective) <= 1e-12 * abs(opt$objective)) sprintf("equal to %.3g (relative)", abs(sum(L_fused) / opt$objective - 1)) else
    cleo_fail("E901", sprintf("per-donor fused losses sum to %.17g, the CV loss of the chosen penalty is %.17g", sum(L_fused), opt$objective))
  n_te <- vapply(smps, function(s) tabulate(parts[[s]], nbins = k), integer(k))      # k x G held-out metacells
  if (!is.matrix(n_te)) n_te <- matrix(n_te, nrow = k)
  gain_tab <- rbindlist(lapply(seq_len(G), function(g) rbind(
    data.table(sample = smps[g], fold = as.character(seq_len(k)), n_heldout_metacells = n_te[, g],
               loss_fused = L_fused[, g], loss_no_fusion = L_none[, g]),
    data.table(sample = smps[g], fold = "all", n_heldout_metacells = sum(n_te[, g]),
               loss_fused = sum(L_fused[, g]), loss_no_fusion = sum(L_none[, g])))))
  gain_tab[, gain := loss_no_fusion - loss_fused]
  gain_tab[, `:=`(gain_per_metacell = gain / n_heldout_metacells, lambda_fusion = exp(opt$minimum),
                  n_failed_folds_fused = sum(is.na(L_fused[, 1])), n_failed_folds_no_fusion = sum(is.na(L_none[, 1])))]
  cat(sprintf("Per-donor held-out fusion gain (extra evaluations after the optimiser) | fused losses vs the CV loss: %s\n", sum_check))
  print(gain_tab[fold == "all", .(sample, n_heldout_metacells, loss_fused, loss_no_fusion, gain, gain_per_metacell)], digits = 6)
}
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
if (!is.null(gain_tab)) fwrite(gain_tab, sm@output$cv_per_sample, sep = "\t")
cleo_log_done(sm)
