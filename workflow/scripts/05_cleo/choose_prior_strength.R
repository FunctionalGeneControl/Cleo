# cleo_choose_prior_strength — ONE prior strength per group (and prior), from the per-sample calibration tables.
# Rule fixed in advance (config cleo.calibration.choice_rule):
#   best           = the SAFE a (safe in EVERY sample of the group) with the lowest mean CV NLL   [default]
#   plateau_centre = centre of the safe a values not significantly worse than a_best (paired p >= 0.05)
# Works for any number of samples: means are taken over the samples of the group, safety must hold in all.
# Safety = each table's `safe` column, i.e. the rule of cleo.calibration.safety_mode in calibrate_prior.R (perm: the
# no-prior permutation cut, the calling rule; lfdr: the old local-FDR cut). The choice rule is the same
# in both modes. Tables without a safety_mode column are lfdr tables (written in older versions or in lfdr mode); the
# tables of one group must all use the same mode, and the mode of the config (E517). lfdr mode: summary + yaml byte-identical to the old ones; perm
# mode adds safety_mode, edge_cut_perm_min, edge_cut_lfdr_min, safe_lfdr_all_samples, perm_n_above_mean (summary) and
# safety_mode, edge_cut_lfdr_min, safe_a_lfdr (yaml).
# Port of: Skin lambda_calibration/priorCalibrationSummary.R (lines 25-125) + the paired test that used to live in
# priorCalibration.R (lines 138-152); same formulas. No-prior runs (identity / daie) get a = 0 directly.
source(file.path(snakemake@scriptdir, "cleo_common.R"))
sm <- snakemake; cleo_open_log(sm)
prior_id <- sm@wildcards$prior
rule_    <- as.character(sm@params$choice_rule)
if (!rule_ %in% c("best", "plateau_centre")) cleo_fail("E510", paste("unknown choice_rule", rule_))

if (prior_id %in% c("identity", "daie")) {
  out <- list(group = sm@wildcards$group, prior = prior_id, target_type = prior_id, a = 0, b = 1,
              choice_rule = "none (no-prior run)", note = "no calibration: a no-prior baseline")
  yaml::write_yaml(out, sm@output$strength)
  fwrite(data.table(note = "no-prior run: no calibration"), sm@output$summary, sep = "\t")
  cleo_log_done(sm); quit(save = "no", status = 0)
}

tl <- lapply(unlist(sm@input$tables), fread, sep = "\t")
modes <- vapply(tl, function(d) if ("safety_mode" %in% names(d)) paste(unique(d$safety_mode), collapse = ",") else "lfdr", "")
if (length(unique(modes)) != 1 || !modes[1] %in% c("perm", "lfdr"))
  cleo_fail("E517", sprintf("the calibration tables of group %s use different / unknown safety modes: %s", sm@wildcards$group,
                            paste(sprintf("%s = %s", basename(unlist(sm@input$tables)), modes), collapse = "; ")))
smode <- modes[1]
# the rule passes safety_mode = "perm" in perm mode only (no key = lfdr, params as f1132de);
# tables made in the other mode (e.g. kept by mtime triggers after a safety_mode change) must not be used silently
cfg_mode <- if (is.null(sm@params$safety_mode)) "lfdr" else as.character(sm@params$safety_mode)
if (!identical(cfg_mode, smode))
  cleo_fail("E517", sprintf(paste("cleo.calibration.safety_mode is %s but the calibration tables of group %s (prior %s) were made",
                                  "in %s mode (stale tables). Rerun the calibration: --forcerun cleo_calibrate_prior"), cfg_mode, sm@wildcards$group, prior_id, smode))
tab <- rbindlist(tl)
cat(sprintf("PARAM  safety mode of the calibration tables: %s\n", smode))
smps <- unique(tab$sample)
cleo_log_count("samples in group", n = paste(smps, collapse = ", "))
if (any(table(tab$sample) != length(unique(tab$a)))) cleo_fail("E510", "calibration tables have different a grids")

pf <- function(smp, a) as.numeric(strsplit(tab$per_fold_nll[tab$sample == smp & tab$a == a], ",")[[1]])
paired_one <- function(smp, a, ref_a) {           # per-sample paired per-fold difference (old priorCalibration.R:140-151)
  d <- pf(smp, a) - pf(smp, ref_a)
  if (all(abs(d) < 1e-12)) return(c(m = 0, se = 0, better = 0, worse = 0))
  c(m = mean(d), se = sd(d) / sqrt(length(d)), better = sum(d < 0), worse = sum(d > 0))
}
agg <- rbindlist(lapply(sort(unique(tab$a)), function(a_val) {
  d <- as.data.frame(tab)[tab$a == a_val, , drop = FALSE]
  pr <- sapply(smps, paired_one, a = a_val, ref_a = 0)
  data.table(a = a_val, mean_delta_nll_vs_noprior = mean(d$delta_nll_vs_noprior), mean_se_nll = mean(d$se_nll),
             builtin_prior_pcor_max = max(d$builtin_prior_pcor_max), edge_cut_min = min(d$edge_cut),
             safe_all_samples = all(d$safe), any_lambda_at_grid_edge = any(d$lambda_at_grid_edge),
             lfdr_edges_mean = mean(d$lfdr_edges), lfdr_prior_edges_mean = mean(d$lfdr_prior_edges),
             n_failed_fits = sum(d$n_failed_fits),
             paired_delta_mean = mean(pr["m", ]), paired_se = sqrt(sum(pr["se", ]^2)) / length(smps),
             per_sample_paired = paste(sprintf("%s %.3f (SE %.3f, better in %d/%d folds)", smps, pr["m", ], pr["se", ],
                                               pr["better", ], pr["better", ] + pr["worse", ]), collapse = "; "))
}))
if (smode == "perm") {                             # perm-mode extras (lfdr mode: the old columns only)
  ex <- tab[, .(safety_mode = "perm", edge_cut_perm_min = min(edge_cut_perm), edge_cut_lfdr_min = min(edge_cut_lfdr),
                safe_lfdr_all_samples = all(safe_lfdr), perm_n_above_mean = mean(perm_n_above)), by = a]
  agg <- merge(agg, ex, by = "a", sort = FALSE)
}
agg[, paired_p := ifelse(paired_se > 0, 2 * pnorm(-abs(paired_delta_mean / paired_se)), NA_real_)]
i_cv  <- which.min(agg$mean_delta_nll_vs_noprior); a_cv <- agg$a[i_cv]
safe_a <- agg$a[agg$safe_all_samples]
if (!length(safe_a)) cleo_fail("E510", "no safe prior strength (not even a = 0)")
sa <- agg[agg$safe_all_samples]
a_best <- sa$a[which.min(sa$mean_delta_nll_vs_noprior)]
vb <- rbindlist(lapply(agg$a, function(a_val) {
  pr <- sapply(smps, paired_one, a = a_val, ref_a = a_best)
  m <- mean(pr["m", ]); se <- sqrt(sum(pr["se", ]^2)) / length(smps)
  data.table(a = a_val, diff_vs_best = m, p_vs_best = if (se > 0) 2 * pnorm(-abs(m / se)) else NA_real_)
}))
agg <- merge(agg, vb, by = "a")
agg[, plateau := safe_all_samples & (a == a_best | (!is.na(p_vs_best) & p_vs_best >= 0.05))]
plat <- agg$a[agg$plateau]; centre <- mean(range(plat))
a_centre <- plat[which.min(abs(plat - centre) + 1e-9 * plat)]       # ties -> the smaller a (as before)
a_rec <- if (rule_ == "best") a_best else a_centre
agg[, recommended := a == a_rec]
print(agg[, .(a, mean_delta_nll_vs_noprior, builtin_prior_pcor_max, edge_cut_min, safe_all_samples,
              paired_delta_mean, paired_se, paired_p, plateau, recommended)], digits = 4)
if (smode == "perm") {
  cat("\nSafety by the permutation cut (active) vs the old local-FDR cut (for comparison only):\n")
  print(agg[, .(a, builtin_prior_pcor_max, edge_cut_perm_min, safe_all_samples, edge_cut_lfdr_min, safe_lfdr_all_samples)], digits = 4)
}
r <- agg[a == a_rec]
cat(sprintf("\nRECOMMENDED a = %g (rule: %s) | a_cv (ignoring safety) = %g | safe a: %s | paired vs no prior %.3f (SE %.3f, p %.3g)\n",
            a_rec, rule_, a_cv, paste(safe_a, collapse = ", "), r$paired_delta_mean, r$paired_se, r$paired_p))
if (a_cv == 0) cat("NOTE: held-out prediction is best WITHOUT the prior (a = 0).\n")
if (!a_cv %in% safe_a) cat(sprintf("NOTE: the CV optimum a = %g is NOT safe; the choice is restricted to safe a.\n", a_cv))
if (any(agg$any_lambda_at_grid_edge)) cat("WARNING: some best lambdas sit at the lambda-grid edge; widen cleo.ridge.lambda_grid.\n")

yaml::write_yaml(c(list(group = sm@wildcards$group, prior = prior_id, target_type = "prior",
                      a = a_rec, b = 1 - a_rec, choice_rule = rule_, a_cv = a_cv, safe_a = as.list(safe_a),
                      samples = as.list(smps), mean_delta_nll_vs_noprior = r$mean_delta_nll_vs_noprior,
                      paired_delta_mean = r$paired_delta_mean, paired_se = r$paired_se, paired_p = r$paired_p,
                      builtin_prior_pcor_max = r$builtin_prior_pcor_max, edge_cut_min = r$edge_cut_min),
                      if (smode == "perm") list(safety_mode = "perm", edge_cut_lfdr_min = r$edge_cut_lfdr_min,
                                                safe_a_lfdr = as.list(agg$a[which(agg$safe_lfdr_all_samples)]))),
                 sm@output$strength)
fwrite(agg, sm@output$summary, sep = "\t")
cleo_log_done(sm)
