# cleo_replicate_edges — the INDEPENDENT replication evidence: fit each sample of the group completely separately
# (ridge only, no fusion: ridgeP on all metacells at its own lambda_min with the group's target), select edges by
# local FDR, and ask how many edges separately fitted samples share, with the same sign, versus chance.
#   * every PAIR of samples: overlap, same-sign overlap, expected by chance n1*n2/N, fold over chance,
#     hypergeometric p, binomial p for sign agreement  (for 2 samples = exactly the old table)
#   * ALL samples together (only when the group has >= 3): edges kept in every sample with one common sign;
#     expected by chance N * prod(n_s / N); Poisson p (approximation, stated in the output)
# Fused networks are NOT used here: fusion pulls samples together, so their agreement is not independent evidence.
# Port of: Skin fit/ridge_network.R (lines 26-80: separate fit + local FDR) and fit/donor_replication.R
# (lines 18-38: replication table), generalised from KerS1/KerS2 to N samples. Figures move to the reports module.
source(file.path(snakemake@scriptdir, "cleo_common.R"))
sm <- snakemake; cleo_open_log(sm)
cuts <- sort(as.numeric(unlist(sm@params$p_cuts)))
smps <- unlist(sm@params$samples); G <- length(smps)
if (G < 2) cleo_fail("E502", "replication needs >= 2 samples")
st <- read_strength(sm@input$strength)
mats <- setNames(unlist(sm@input$matrices), smps)
lams <- rbindlist(lapply(unlist(sm@input$ridge), fread, sep = "\t")); lam_of <- setNames(lams$lambda_min, lams$sample)

fits <- lapply(smps, function(s) {
  Y <- read_feature_matrix(mats[[s]], label = s)
  A <- read_prior_adjacency(sm@input$prior, colnames(Y))
  S <- covML(Y); Q <- target_for(st, A, S = S)
  P <- fit_ridge(S, lam_of[[s]], Q)
  if (is.null(P)) cleo_fail("E502", sprintf("%s: separate ridge fit failed at lambda %g", s, lam_of[[s]]))
  pc <- to_pcor(P); ut <- upper.tri(pc); ln <- p_nonnull(pc[ut])
  cat(sprintf("%-12s lambda_min %.6g | eta0 %.3f | edges P>0.9: %d | P>0.5: %d\n", s, lam_of[[s]], ln$eta0,
              sum(ln$p > 0.9), sum(ln$p > 0.5)))
  list(feats = colnames(Y), w = pc[ut], p = ln$p, idx = which(ut, arr.ind = TRUE))
}); names(fits) <- smps
for (s in smps) if (!identical(fits[[s]]$feats, fits[[1]]$feats)) cleo_fail("E501", "feature order differs between samples")
N <- length(fits[[1]]$w)

pair_row <- function(a, b, cc) {
  s1 <- fits[[a]]$p > cc; s2 <- fits[[b]]$p > cc; n1 <- sum(s1); n2 <- sum(s2)
  both <- s1 & s2; ss <- both & sign(fits[[a]]$w) == sign(fits[[b]]$w); ex <- n1 * n2 / N
  data.table(comparison = paste(a, b, sep = " vs "), n_samples = 2L, cut = cc, edges = paste(n1, n2, sep = " / "),
             overlap = sum(both), same_sign = sum(ss), same_sign_pct = if (sum(both)) 100 * sum(ss) / sum(both) else NA_real_,
             expected_by_chance = ex, fold_over_chance = if (ex > 0) sum(ss) / ex else NA_real_,
             p_overlap = phyper(sum(both) - 1, n1, N - n1, n2, lower.tail = FALSE), p_method = "hypergeometric",
             p_sign = if (sum(both)) binom.test(sum(ss), sum(both), 0.5, alternative = "greater")$p.value else NA_real_)
}
all_row <- function(cc) {
  K <- sapply(smps, function(s) fits[[s]]$p > cc); Wm <- sapply(smps, function(s) fits[[s]]$w)
  inall <- apply(K, 1, all); ss <- inall & apply(sign(Wm), 1, function(v) all(v == v[1]))
  ns <- colSums(K); ex <- N * prod(ns / N)
  data.table(comparison = paste0("all ", G, " samples"), n_samples = G, cut = cc, edges = paste(ns, collapse = " / "),
             overlap = sum(inall), same_sign = sum(ss), same_sign_pct = if (sum(inall)) 100 * sum(ss) / sum(inall) else NA_real_,
             expected_by_chance = ex, fold_over_chance = if (ex > 0) sum(ss) / ex else NA_real_,
             p_overlap = ppois(sum(inall) - 1, ex, lower.tail = FALSE), p_method = "Poisson approximation",
             p_sign = if (sum(inall)) binom.test(sum(ss), sum(inall), 2 * 0.5^G, alternative = "greater")$p.value else NA_real_)
}
prs <- combn(smps, 2, simplify = FALSE)
rep_tab <- rbindlist(c(lapply(cuts, function(cc) rbindlist(lapply(prs, function(pp) pair_row(pp[1], pp[2], cc)))),
                       if (G >= 3) lapply(cuts, all_row) else list()))
cat("\n==== REPLICATION ACROSS SEPARATELY FITTED SAMPLES ====\n"); print(rep_tab, digits = 3)
fwrite(rep_tab, sm@output$table, sep = "\t")

f1 <- fits[[1]]
re <- data.table(node_1 = f1$feats[f1$idx[, 1]], node_2 = f1$feats[f1$idx[, 2]])
for (s in smps) { re[[paste0("pcor_", s)]] <- fits[[s]]$w; re[[paste0("p_nonnull_", s)]] <- fits[[s]]$p }
fwrite(re, sm@output$ridge_edges, sep = "\t")
cleo_log_done(sm)
