# cleo_calibrate_prior — ONE sample: how strong may the prior be?
# For each a on the grid: 10-fold CV held-out NLL over the lambda grid (target Q = a*L + (1-a)*I), the best lambda,
# a full-data fit at that lambda -> an EDGE CUT -> the safety check: built-in prior pcor < safety_margin x edge cut.
# The edge cut depends on cleo.calibration.safety_mode:
#   perm (default): the SAME rule as network calling (cleo.calling.mode perm_noprior): the sample's NO-PRIOR PERMUTATION
#        NULL at that a's best lambda (every feature column shuffled independently across the metacells, refitted with
#        the identity target at the same lambda; n_perm shuffles = cleo.calling.n_perm unless cleo.calibration.
#        safety_n_perm, a test-only override; the seed of perm_null.R unit "sample") -> ONE FDR over all pairs
#        (perm_lib.R perm_call) -> edge cut = the lowest |pcor| called at FDR <= cleo.calling.network_fdr (=
#        calling_summary.tsv cutoff_abs_pcor before the prior floor). The null does not depend on a except through
#        lambda: it is fitted ONCE per distinct best lambda (cost = distinct lambdas x n_perm refits, logged).
#   lfdr (the rule in older versions; Skin reproductions): fdrtool empirical-null local FDR on the full-data fit ->
#        edge cut = smallest |pcor| with P(non-null) > lfdr_cut. The table is then byte-identical to the old one.
# Nothing called / kept -> edge cut Inf (nothing, the prior included, can pass it) -> safe.
# Per-fold NLL at each a's best lambda is stored for the PAIRED comparison with a = 0 done per group in
# choose_prior_strength.R.
# Port of: Skin lambda_calibration/priorCalibration.R (lines 61-161), logic unchanged in lfdr mode; differences:
#   * failed fits are counted and logged (old: silently NA, priorCalibration.R:94-95)
#   * prior read from the prior_edges.tsv of this run; matrix from parquet; no plots (reports module draws them)
#   * fixed-|pcor| safety mode dropped (superseded)
#   * safety_mode perm added (default)
source(file.path(snakemake@scriptdir, "cleo_common.R"))
source(file.path(snakemake@scriptdir, "perm_lib.R"))
perm_set_seed_table(snakemake@params[["seed_table"]])
sm <- snakemake; cleo_open_log(sm)
p <- sm@params
a_grid   <- sort(unique(as.numeric(unlist(p$a_grid))))
k_fold   <- as.integer(p$k_fold)
lfdr_cut <- as.numeric(p$lfdr_cut); margin <- as.numeric(p$safety_margin)
lg       <- p$lambda_grid
lam_grid <- exp(seq(log(as.numeric(lg$min)), log(as.numeric(lg$max)), length.out = as.integer(lg$n)))
if (!0 %in% a_grid) cleo_fail("E510", "a_grid must include 0 (the no-prior reference for the paired comparison)")
if (any(a_grid >= 1) || margin <= 0 || margin > 1) cleo_fail("E510", "a must be < 1 and 0 < safety_margin <= 1")

# ---- safety mode (E517: never a silent fallback) --------------------------------------------------------------------
# The rule passes `safety_mode` and the perm-only params (key_root, n_perm, safety_n_perm, network_fdr, calling_mode,
# seed, group_samples) ONLY in perm mode, so in lfdr mode the rule's params are exactly
# those in older versions (no params-trigger rerun). Hence: NO safety_mode key at all = lfdr (the old rule); a key that
# is present but empty / unknown = E517.
one_value <- function(x) !is.null(x) && length(unlist(x)) == 1 && !is.na(unlist(x)[1])
smode <- if (!"safety_mode" %in% names(p)) "lfdr" else if (one_value(p$safety_mode)) as.character(unlist(p$safety_mode)) else NA_character_
if (is.na(smode) || !smode %in% c("perm", "lfdr"))
  cleo_fail("E517", sprintf("cleo.calibration.safety_mode = '%s' (perm or lfdr)", paste(unlist(p$safety_mode), collapse = ", ")))
if (smode == "perm") {
  cmode <- if (one_value(p$calling_mode)) as.character(unlist(p$calling_mode)) else NA_character_
  if (!identical(cmode, "perm_noprior"))      # safety must be judged by the rule that calls the networks
    cleo_fail("E517", sprintf("cleo.calibration.safety_mode is perm but cleo.calling.mode is '%s': the permutation safety cut is the perm_noprior calling rule. Set cleo.calibration.safety_mode: lfdr (or cleo.calling.mode: perm_noprior)",
                              paste(unlist(p$calling_mode), collapse = ", ")))
  fdr <- if (one_value(p$network_fdr)) suppressWarnings(as.numeric(unlist(p$network_fdr))) else NA_real_
  if (is.na(fdr) || fdr <= 0 || fdr >= 1)
    cleo_fail("E517", sprintf("cleo.calling.network_fdr = '%s' (must be in (0, 1))", paste(unlist(p$network_fdr), collapse = ", ")))
  override <- one_value(p$safety_n_perm)
  np_raw <- if (override) unlist(p$safety_n_perm) else unlist(p$n_perm)
  n_perm <- suppressWarnings(as.numeric(np_raw))
  if (length(n_perm) != 1 || is.na(n_perm) || n_perm < 1 || n_perm != round(n_perm))
    cleo_fail("E517", sprintf("%s = '%s' (a whole number >= 1)", if (override) "cleo.calibration.safety_n_perm" else "cleo.calling.n_perm",
                              paste(np_raw, collapse = ", ")))
  n_perm <- as.integer(n_perm)
  base_seed <- if (one_value(p$seed)) suppressWarnings(as.integer(unlist(p$seed))) else NA_integer_
  if (is.na(base_seed)) cleo_fail("E517", sprintf("seed = '%s' (a whole number)", paste(unlist(p$seed), collapse = ", ")))
  if (!one_value(p$key_root)) cleo_fail("E517", "key_root (the root of the null's seed key) is not set")
  gs <- as.character(unlist(p$group_samples))
  if (!length(gs) || !sm@wildcards$sample %in% gs)
    cleo_fail("E517", sprintf("group_samples (%s) must list the samples of group %s, including %s", paste(gs, collapse = ", "),
                              sm@wildcards$group, sm@wildcards$sample))
  ck <- perm_calib_key(as.character(unlist(p$key_root)), sm@wildcards$group, sm@wildcards$prior, sm@wildcards$sample, length(gs))
  sd <- perm_seed(base_seed, ck$key)
  cat(sprintf("PARAM  safety_mode perm: no-prior permutation null per distinct best lambda | n_perm %d%s | FDR <= %g (cleo.calling.network_fdr) | safety_margin %g\n",
              n_perm, if (override) " (cleo.calibration.safety_n_perm: TEST OVERRIDE, not the calling n_perm)" else " (= cleo.calling.n_perm)", fdr, margin))
  cat(sprintf("SEED   [safety null]: seed %d = %d + offset %d (key '%s'; = the calling null of %s, the called %s network of this sample)\n",
              sd$seed, base_seed, sd$offset, sd$key, ck$network, if (length(gs) == 1) "1-sample group's ridge-only" else "single-sample"))
} else {
  cat(sprintf("PARAM  safety_mode lfdr: fdrtool local FDR, edge cut = smallest |pcor| with P(non-null) > %g | safety_margin %g (the rule before 10 Nov 2026)\n",
              lfdr_cut, margin))
}

Y <- read_feature_matrix(sm@input$matrix, label = sm@wildcards$sample)
feats <- colnames(Y); pdim <- length(feats)
A <- read_prior_adjacency(sm@input$prior, feats)
cleo_log_count("metacells x features", n = sprintf("%d x %d", nrow(Y), pdim))
cleo_log_count("prior edges among features", n = sum(A) / 2)

folds <- make_folds(nrow(Y), k_fold)
S_all <- covML(Y)
up <- upper.tri(A); pe <- up & A > 0
res <- list(); pcs <- list(); lam_i <- integer(0); n_failed <- 0L; n_excl <- 0L; t0 <- Sys.time()
for (a in a_grid) {
  Q  <- make_target(A, a)
  cv <- cv_curve(Y, folds, lam_grid, Q)
  report_failures(cv, sprintf("a = %g", a)); n_failed <- n_failed + cv$n_failed_fits; n_excl <- n_excl + cv$n_lambda_excluded
  i   <- which.min(cv$mean)
  lam <- lam_grid[i]
  P   <- fit_ridge(S_all, lam, Q)
  if (is.null(P)) cleo_fail("E502", sprintf("full-data fit failed at a = %g, lambda = %g", a, lam))
  pc  <- to_pcor(P)
  if (smode == "perm") {       # perm: the fdrtool columns are for comparison only; a failure there must not stop the run
    ln <- tryCatch(p_nonnull(pc[up]), error = function(e) {
      cleo_warn("W518", sprintf("%s, a = %g: fdrtool failed (%s); lfdr_edges, lfdr_prior_edges, lfdr_eta0, edge_cut_lfdr, safe_lfdr are NA",
                                sm@wildcards$sample, a, conditionMessage(e)))
      NULL })
  } else ln <- p_nonnull(pc[up])                                   # lfdr mode: unchanged (a failure stops the run)
  if (is.null(ln)) { kept <- NA; ln <- list(eta0 = NA_real_); edge_cut <- NA_real_ } else {
  kept <- ln$p > lfdr_cut
  edge_cut <- if (any(kept)) min(abs(pc[up][kept])) else Inf     # nothing kept -> nothing (incl. prior) can pass
  }
  bi  <- if (a > 0) builtin_prior_pcor(Q, A) else 0
  res[[length(res) + 1]] <- data.frame(
    sample = sm@wildcards$sample, a = a, b = 1 - a, best_lambda = lam,
    lambda_at_grid_edge = i %in% c(1, length(lam_grid)),
    min_mean_nll = cv$mean[i], se_nll = cv$se[i],
    builtin_prior_pcor_max = bi, lfdr_edges = if (anyNA(kept)) NA_integer_ else sum(kept),
    lfdr_prior_edges = if (anyNA(kept)) NA_integer_ else sum(kept & pe[up]),
    lfdr_eta0 = ln$eta0, edge_cut = edge_cut, safety_margin = margin, safe = calib_safe(bi, margin, edge_cut),
    n_failed_fits = cv$n_failed_fits, n_lambda_excluded = cv$n_lambda_excluded,
    per_fold_nll = paste(signif(cv$nll[, i], 12), collapse = ","))
  r <- res[[length(res)]]
  if (smode == "perm") { pcs[[length(pcs) + 1]] <- pc[up]; lam_i <- c(lam_i, i) }
  cat(sprintf("  a = %-6g | best lambda %-10.4g%s | CV NLL %9.3f (se %.3f) | built-in prior pcor %.4f | %s %.4f -> %s | local-FDR edges %d (prior %d)\n",
              a, lam, if (r$lambda_at_grid_edge) " [GRID EDGE]" else "", r$min_mean_nll, r$se_nll, bi,
              if (smode == "perm") "lfdr edge cut (not used)" else "edge cut", edge_cut,
              if (smode == "perm") (if (is.na(r$safe)) "lfdr NA" else if (r$safe) "safe by lfdr" else "unsafe by lfdr") else if (r$safe) "SAFE" else "UNSAFE",
              r$lfdr_edges, r$lfdr_prior_edges))
}
tab <- do.call(rbind, res)
tab$delta_nll_vs_noprior <- tab$min_mean_nll - tab$min_mean_nll[tab$a == 0][1]

if (smode == "perm") {
  # ---- the permutation safety: ONE null per distinct best lambda (the cache), the cut of every a ----------------------
  ul <- sort(unique(lam_i))
  cat(sprintf("PERM SAFETY COST: %d distinct best lambda value(s) over %d a values -> %d x %d = %d null refits (identity target)\n",
              length(ul), length(a_grid), length(ul), n_perm, length(ul) * n_perm))
  pcut <- vector("list", length(a_grid))
  for (li in ul) {
    js <- which(lam_i == li); lam <- lam_grid[li]
    t1 <- Sys.time()
    ex <- perm_null_ridge_expected(Y, lam, lapply(pcs[js], abs), n_perm, sd$seed,
                                   label = sprintf("%s safety null (lambda %g)", sm@wildcards$sample, lam))
    cat(sprintf("NULL   lambda %-10.4g: %d refits in %.1f s, used by a = %s%s\n", lam, n_perm,
                as.numeric(difftime(Sys.time(), t1, units = "secs")), paste(a_grid[js], collapse = ", "),
                if (length(js) > 1) sprintf(" (CACHE: one null for %d a values)", length(js)) else ""))
    for (k in seq_along(js)) pcut[[js[k]]] <- perm_safety_cut(pcs[[js[k]]], ex[[k]], fdr)
  }
  tab$safety_mode        <- "perm"
  tab$edge_cut_lfdr      <- tab$edge_cut
  tab$safe_lfdr          <- tab$safe
  tab$edge_cut_perm      <- vapply(pcut, function(x) as.numeric(x$edge_cut), 0)
  tab$perm_n_above       <- vapply(pcut, function(x) as.integer(x$n_above), 0L)
  tab$perm_expected_null <- vapply(pcut, function(x) as.numeric(x$expected_null), 0)
  tab$perm_estimated_fdr <- vapply(pcut, function(x) as.numeric(x$estimated_fdr), 0)
  tab$safe_perm          <- calib_safe(tab$builtin_prior_pcor_max, margin, tab$edge_cut_perm)
  tab$perm_network_fdr   <- fdr
  tab$perm_n_perm        <- n_perm
  tab$perm_seed          <- sd$seed
  tab$perm_seed_offset   <- sd$offset
  tab$edge_cut           <- tab$edge_cut_perm               # the ACTIVE rule (read by choose_prior_strength.R)
  tab$safe               <- tab$safe_perm
  for (j in seq_len(nrow(tab)))
    cat(sprintf("  a = %-6g | perm edge cut %s (%d pairs at FDR <= %g, expected null %s) | lfdr edge cut %.4f | built-in prior pcor %.4f -> %s%s\n",
                tab$a[j], if (is.finite(tab$edge_cut_perm[j])) sprintf("%.4f", tab$edge_cut_perm[j]) else "Inf (nothing called)",
                tab$perm_n_above[j], fdr, if (is.na(tab$perm_expected_null[j])) "NA" else sprintf("%.3f", tab$perm_expected_null[j]),
                tab$edge_cut_lfdr[j], tab$builtin_prior_pcor_max[j], if (tab$safe[j]) "SAFE" else "UNSAFE",
                if (is.na(tab$safe_lfdr[j])) " (lfdr rule: NA)" else if (tab$safe_perm[j] != tab$safe_lfdr[j]) sprintf(" (lfdr rule: %s)", if (tab$safe_lfdr[j]) "safe" else "unsafe") else ""))
  # nothing called at an a -> cut Inf -> safe (the prior cannot put an edge into an empty network), but SAY it
  none <- tab$a[tab$perm_n_above == 0]
  if (length(none))
    cleo_warn("W517", sprintf("%s: nothing called at permutation FDR <= %g for a = %s -> edge cut Inf, counted SAFE in this sample%s",
                              sm@wildcards$sample, fdr, paste(none, collapse = ", "),
                              if (0 %in% none) ". Also at a = 0 (NO prior): this sample's own network is EMPTY at this FDR, so it constrains no a; the group's choice is decided by its other samples. In a 1-sample group there are none: nothing constrains the a values where nothing is called (all safe), and the safe-set decision rests on this sample's a values where something is called only. Check its metacells / feature matrix" else ""))
}
cleo_log_count("total failed fits (all a)", n = n_failed)
cat(sprintf("Calibration time: %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
fwrite(tab, sm@output[[1]], sep = "\t")
cleo_log_done(sm)
