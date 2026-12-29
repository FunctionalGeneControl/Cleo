# cleo_tune_ridge — ONE sample: ridge penalty lambda by k-fold CV, with the group's prior strength.
# Writes lambda_min (used downstream) and lambda_1se (largest lambda within 1 SE; reported), and the ACTUAL fold of
# every metacell, which the fusion fit reuses so ridge and fusion are tuned on the same folds.
# Port of: Skin fit/ridge_cv.R (lines 53-164), same target, folds (seed 42), lambda grid and 1-SE rule; differences:
#   * no dummy columns / no silent column removal (old add_dummies_adj + clean_Y, ridge_cv.R:19-26, 59-66) -> E501
#   * failed fits counted and logged, lambdas with a failed fold excluded (old: scored 1e15, ridge_cv.R:73-80)
#   * the obsolete in-script prior-strength diagnostic (ridge_cv.R:124-148) is gone (calibration does it properly)
#   * no plot (reports module); the per-fold table is kept for the report
source(file.path(snakemake@scriptdir, "cleo_common.R"))
sm <- snakemake; cleo_open_log(sm)
p <- sm@params
k_fold   <- as.integer(p$k_fold)
lg       <- p$lambda_grid
lam_grid <- exp(seq(log(as.numeric(lg$min)), log(as.numeric(lg$max)), length.out = as.integer(lg$n)))

Y <- read_feature_matrix(sm@input$matrix, label = sm@wildcards$sample)
A <- read_prior_adjacency(sm@input$prior, colnames(Y))
st <- read_strength(sm@input$strength)
Q <- target_for(st, A, S = covML(Y))
cat(sprintf("Target: %s | a = %g | b = %g | built-in prior pcor %.4f\n", st$target_type, as.numeric(st$a),
            as.numeric(st$b), builtin_prior_pcor(Q, A)))
cleo_log_count("metacells x features", n = sprintf("%d x %d", nrow(Y), ncol(Y)))

folds <- make_folds(nrow(Y), k_fold)
cv <- cv_curve(Y, folds, lam_grid, Q)
report_failures(cv, "ridge CV")
i_min <- which.min(cv$mean)
thr   <- cv$mean[i_min] + cv$se[i_min]
log_l <- log(lam_grid)
i_1se <- max(which(cv$ok & cv$mean <= thr))
pinned <- i_1se == length(lam_grid)
cat(sprintf("lambda_min = %.6g | lambda_1se = %s | grid edge at min: %s\n", lam_grid[i_min],
            if (pinned) "unbounded (plateau to grid edge)" else sprintf("%.6g", lam_grid[i_1se]),
            i_min %in% c(1, length(lam_grid))))

fwrite(data.table(sample = sm@wildcards$sample, lambda_min = lam_grid[i_min], lambda_1se = lam_grid[i_1se],
                  pinned_1se = pinned, min_mean_nll = cv$mean[i_min], se_nll = cv$se[i_min],
                  target_type = st$target_type, a = as.numeric(st$a),
                  n_failed_fits = cv$n_failed_fits, n_lambda_excluded = cv$n_lambda_excluded,
                  curve_lambda = paste(signif(lam_grid, 8), collapse = ","),
                  curve_mean_nll = paste(signif(cv$mean, 10), collapse = ",")),
       sm@output$lam, sep = "\t")
fwrite(data.table(metacell = rownames(Y), sample_row = seq_len(nrow(Y)), fold_id = fold_of_row(folds, nrow(Y))),
       sm@output$folds, sep = "\t")
cleo_log_done(sm)
