# cleo_perm_null_group / cleo_perm_null_sample — the NO-PRIOR PERMUTATION NULL of one network unit
# (cleo.calling.mode perm_noprior; perm_lib.R has the rules and references).
# unit = "group"  : the networks of cleo_build_network's table: a FUSED group (>= 2 samples): ONE null fused fit per
#                   shuffle gives every donor's null pcors (fused_<s>) and their mean over the BUILT donors (the null
#                   average); a 1-sample group: the ridge-only network (ridge_<s>).
#        "sample" : one single-sample network (cleo_build_sample_network's table; single_<s>).
# Per shuffle b = 1..n_perm: within each sample every feature column is shuffled independently across the metacells,
# then refitted with the IDENTITY target (no prior) and the SAME penalties as the real fit, read from the real fit's own
# files and never re-tuned: fused = fusion_fit.rds$lambda (ridge diagonal x n_g + the fusion penalty, maxit as the
# real fit); single / ridge-only = the sample's lambda_min (ridge/<s>.ridge.tsv). Before the nulls, the saved real pcors
# are checked to come from these penalties (fused: the saved Plist + one real refit at the saved lambda matrix must
# reproduce it; single / ridge-only: one real refit at lambda_min) -> E516.
# Saved per pair (null.tsv.gz, the SAME rows and order as the network's edges.tsv.gz): null_exp_<net> = the expected
# number of null pairs (all pairs, averaged over the shuffles) with |null pcor| >= |pcor_<net>| of this pair
# (<net> = a sample name, "average", or "" for a single-sample table -> null_exp). BLOCK NULL (cleo.calling.block_null,
# supplementary, internal; perm_lib.R): block_null_exp_<net>, counted over DIRECT-REGULATORY pairs only (NA elsewhere).
# null_summary.tsv: one row per network and null: n_perm, seed, seed_offset, seed_key, target, penalties, mean null |pcor|,
# mean per-shuffle max |null pcor|, failed fits (always 0: a failed null fit stops the run, E515).
# perm_noprior builds every network: a W561 stub or a not-built donor is an error here (E561).
source(file.path(snakemake@scriptdir, "cleo_common.R"))
source(file.path(snakemake@scriptdir, "perm_lib.R"))
perm_set_seed_table(snakemake@params[["seed_table"]])
sm <- snakemake; cleo_open_log(sm)
p <- sm@params
unit <- p$unit; B <- as.integer(p$n_perm); base_seed <- as.integer(p$seed)
blk <- isTRUE(as.logical(p$block_null)); Bb <- as.integer(p$block_n_perm)
smps <- unlist(p$samples); G <- length(smps)
if (!unit %in% c("group", "sample")) cleo_fail("E901", sprintf("unknown null unit '%s'", unit))
if (is.na(B) || B < 1) cleo_fail("E516", sprintf("cleo.calling.n_perm = %s", p$n_perm))
key_root <- sprintf("%s|%s|%s|%s", p$key_root, sm@wildcards$group, sm@wildcards$prior,
                    if (unit == "group") "group" else paste0("sample_", sm@wildcards$sample))
lab <- key_root
cat(sprintf("PARAM  null unit %s | n_perm %d | block null %s (n_perm %s) | base seed %d | target identity (no prior)\n",
            lab, B, blk, if (blk) Bb else "-", base_seed))

ftype <- { ft <- fread(sm@input$features, sep = "\t", na.strings = c("", "NA")); setNames(ft$type, ft$feature) }

# ---- perm_noprior builds every network: a W561 stub or an excluded donor here is an error ------
if (cleo_is_stub(sm@input$edges))
  cleo_fail("E561", sprintf("%s: the edge table is a W561 not-built stub, but perm_noprior builds every network (a table from another calling mode or an older run: rerun the build rule)", lab))

e <- read_tsv_any(sm@input$edges)
st <- read_strength(sm@input$strength)
mats <- setNames(unlist(sm@input$matrices), smps)
Ylist <- lapply(smps, function(s) read_feature_matrix(mats[[s]], label = s)); names(Ylist) <- smps
feats <- colnames(Ylist[[1]])
for (s in smps) if (!identical(colnames(Ylist[[s]]), feats)) cleo_fail("E501", sprintf("feature order differs between %s and %s", smps[1], s))
if (!identical(sort(feats), sort(names(ftype)))) cleo_fail("E512", "the feature matrices and selected_features.tsv list different features")
ut <- upper.tri(diag(length(feats))); idx <- which(ut, arr.ind = TRUE)
pk <- paste(feats[idx[, 1]], feats[idx[, 2]], sep = "|")
m <- match(paste(e$node_1, e$node_2, sep = "|"), pk)
if (anyNA(m) || anyDuplicated(m) || length(m) != length(pk))
  cleo_fail("E516", sprintf("%s: the edge table's pairs are not the %d pairs of the feature matrices in node order", lab, length(pk)))
I <- diag(length(feats))
direct <- edge_class_of(edge_type6(unname(ftype[e$node_1]), unname(ftype[e$node_2]))) == "direct_regulatory"
enh_cols <- which(unname(ftype[feats]) == "Enhancer")
TOL <- 1e-8          # saved pcors are text with 15 significant digits; the same fit agrees to ~1e-15

# ---- the real fit's penalties (never re-tuned) and the networks of this unit ---------------------------------------
gsum <- if (unit == "group") cleo_group_summary(sm@input$summary) else NULL
if (unit == "group" && (gsum$stub || length(gsum$not_built)))
  cleo_fail("E561", sprintf("%s: network_summary.tsv lists not-built networks, but perm_noprior builds every network", lab))
built <- smps                                   # every donor (no W561 exclusion under perm_noprior)
if (unit == "group" && G >= 2) {
  fus <- readRDS(sm@input$fit)
  if (!identical(fus$samples, smps) || !identical(fus$features, feats)) cleo_fail("E516", sprintf("%s: the fusion fit's samples / features differ from the inputs", lab))
  lam <- fus$lambda
  if (!is.matrix(lam) || !all(dim(lam) == G)) cleo_fail("E516", sprintf("%s: fusion_fit.rds has no G x G lambda matrix", lab))
  maxit <- as.integer(p$maxit)
  ns <- sapply(Ylist, nrow)
  for (s in built) {                       # the saved pcors are this fit's (so its penalties are the real fit's)
    d <- max(abs(to_pcor(fus$Plist[[s]])[ut][m] - e[[paste0("pcor_", s)]]))
    cat(sprintf("CHECK  [%s]: saved pcor_%s vs the fusion fit: max |diff| %.3g (tolerance %g)\n", lab, s, d, TOL))
    if (!is.finite(d) || d > TOL) cleo_fail("E516", sprintf("%s: saved pcor_%s differs from fusion_fit.rds by %.3g", lab, s, d))
  }
  # ... and the lambda matrix reproduces that fit: one REAL refit (the real targets) at fus$lambda must give the saved Plist
  A <- read_prior_adjacency(sm@input$prior, feats)
  Preal <- tryCatch(ridgeP.fused(Slist = lapply(Ylist, covML), ns = ns, Tlist = lapply(Ylist, function(Y) target_for(st, A, S = covML(Y))),
                                 lambda = lam, maxit = maxit, verbose = FALSE), error = function(err) NULL)
  if (is.null(Preal)) cleo_fail("E516", sprintf("%s: the real refit at the fusion fit's lambda matrix failed", lab))
  d <- max(vapply(seq_len(G), function(g) max(abs(to_pcor(Preal[[g]]) - to_pcor(fus$Plist[[smps[g]]]))), 0))
  cat(sprintf("CHECK  [%s]: a real refit at the fusion fit's lambda matrix vs its saved Plist: max |pcor diff| %.3g (tolerance %g)\n", lab, d, TOL))
  if (!is.finite(d) || d > TOL) cleo_fail("E516", sprintf("%s: the fusion fit's lambda matrix does not reproduce its own fit (max |pcor diff| %.3g)", lab, d))
  pen_txt <- sprintf("fused: lambda matrix diag (ridge x n_g) %s, off-diagonal (fusion) %s, maxit %d",
                     paste(signif(diag(lam), 10), collapse = ","), signif(lam[1, 2], 10), maxit)
  fit_null <- function(Ysh) {
    Pl <- tryCatch(ridgeP.fused(Slist = lapply(Ysh, covML), ns = ns, Tlist = rep(list(I), G), lambda = lam, maxit = maxit, verbose = FALSE),
                   error = function(err) NULL)
    if (is.null(Pl)) return(NULL)
    names(Pl) <- smps
    pcs <- lapply(Pl[built], function(P) to_pcor(P)[ut])
    if (length(built)) c(pcs, list(average = Reduce(`+`, pcs) / length(built))) else pcs
  }
  nets <- c(built, if (length(built)) "average")
  real_col <- setNames(paste0("pcor_", nets), nets)
} else {
  rid <- fread(unlist(sm@input$ridge)[1], sep = "\t")
  s1 <- if (unit == "sample") sm@wildcards$sample else smps[1]
  if (!identical(as.character(rid$sample[1]), s1)) cleo_fail("E516", sprintf("%s: the ridge file is for sample %s", lab, rid$sample[1]))
  lam <- as.numeric(rid$lambda_min[1])
  if (unit == "sample") { Ylist <- Ylist[s1]; smps <- s1 }
  Y <- Ylist[[1]]
  A <- read_prior_adjacency(sm@input$prior, feats)
  P <- fit_ridge(covML(Y), lam, target_for(st, A, S = covML(Y)))          # the real fit, once: same penalty check
  if (is.null(P)) cleo_fail("E516", sprintf("%s: the real ridge refit failed at lambda %g", lab, lam))
  pc_col <- if (unit == "sample") "pcor" else paste0("pcor_", s1)
  d <- max(abs(to_pcor(P)[ut][m] - e[[pc_col]]))
  cat(sprintf("CHECK  [%s]: saved %s vs a real refit at lambda_min %.6g: max |diff| %.3g (tolerance %g)\n", lab, pc_col, lam, d, TOL))
  if (!is.finite(d) || d > TOL) cleo_fail("E516", sprintf("%s: saved %s differs from the real refit at lambda_min by %.3g", lab, pc_col, d))
  pen_txt <- sprintf("ridge: lambda_min %s", signif(lam, 10))
  fit_null <- function(Ysh) {
    Pn <- fit_ridge(covML(Ysh[[1]]), lam, I)
    if (is.null(Pn)) NULL else setNames(list(to_pcor(Pn)[ut]), s1)
  }
  nets <- s1
  real_col <- setNames(pc_col, nets)
}
cat(sprintf("PENALTIES [%s]: %s (the real fit's; identity target in the null)\n", lab, pen_txt))
out_name <- function(net) if (unit == "sample") "" else paste0("_", net)

# ---- the nulls ----------------------------------------------------------------------------------------------------
run_null <- function(what, n_perm, shuffle, mask) {
  sd <- perm_seed(base_seed, paste(key_root, what, sep = "|"))
  cat(sprintf("SEED   [%s %s null]: seed %d = %d + offset %d (key '%s')\n", lab, what, sd$seed, base_seed, sd$offset, sd$key))
  set.seed(sd$seed)
  real_abs <- lapply(nets, function(n) abs(e[[real_col[[n]]]][mask])); names(real_abs) <- nets
  cnt <- lapply(real_abs, function(r) numeric(length(r)))
  sum_abs <- setNames(numeric(length(nets)), nets); sum_max <- sum_abs
  t0 <- Sys.time()
  for (b in seq_len(n_perm)) {
    pcs <- fit_null(lapply(Ylist, shuffle))
    if (is.null(pcs)) cleo_fail("E515", sprintf("%s: %s null fit %d of %d failed (identity target, the real penalties)", lab, what, b, n_perm))
    for (n in nets) {
      v <- abs(pcs[[n]][m][mask])
      cnt[[n]] <- cnt[[n]] + perm_exceed(real_abs[[n]], v)
      sum_abs[[n]] <- sum_abs[[n]] + mean(v); sum_max[[n]] <- sum_max[[n]] + max(v)
    }
    if (b %% 100 == 0 || b == n_perm) cat(sprintf("  %s null: %d / %d shuffles (%.1f s)\n", what, b, n_perm, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  }
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  cat(sprintf("TIME   [%s %s null]: %d fits in %.1f s (%.3f s per fit)\n", lab, what, n_perm, secs, secs / n_perm))
  list(exp = lapply(cnt, function(x) x / n_perm),
       summ = data.table(network = nets, null = what, n_perm = n_perm, seed = sd$seed, seed_offset = sd$offset, seed_key = sd$key,
                         target = "identity", penalties = pen_txt, n_pairs_counted = sum(mask),
                         mean_null_abs_pcor = unname(sum_abs / n_perm), mean_max_null_abs_pcor = unname(sum_max / n_perm),
                         n_failed_fits = 0L))
}
all_pairs <- rep(TRUE, nrow(e))
main <- run_null("main", B, perm_shuffle_cols, all_pairs)
res <- data.table(node_1 = e$node_1, node_2 = e$node_2)
for (n in nets) res[[paste0("null_exp", out_name(n))]] <- main$exp[[n]]
summ <- main$summ
if (blk) {
  bl <- run_null("block", Bb, function(Y) perm_shuffle_block(Y, enh_cols), direct)
  for (n in nets) { v <- rep(NA_real_, nrow(e)); v[direct] <- bl$exp[[n]]; res[[paste0("block_null_exp", out_name(n))]] <- v }
  summ <- rbind(summ, bl$summ)
}
fwrite(res, sm@output$null, sep = "\t")
fwrite(summ, sm@output$summary, sep = "\t")
print(summ[, .(network, null, n_perm, seed, n_pairs_counted, mean_null_abs_pcor, mean_max_null_abs_pcor)], digits = 4)
cleo_log_count(sprintf("%s: null networks", lab), n = length(nets))
cleo_log_done(sm)
