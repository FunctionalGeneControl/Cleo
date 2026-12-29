# ns_prior_effect_sample — PRIOR EFFECT PER SAMPLE, paired metacell bootstrap (ported from
# module 11 at 1c83012, workflow/scripts/11_network_analysis/prior_effect_sample.R).
# ONE sample of ONE group (its prior strength is the group's). Real (prior-informed) vs identity (data-only) is the SAME
# data with two targets: a paired comparison within the sample, not a between-group test.
#   * Each arm's single-sample fit is redone exactly as module 05 makes it (build_sample_network.R: all the sample's
#     metacells, the arm's own CV lambda_min from cleo_tune_ridge, the group's prior strength / target), with module 05's
#     OWN functions (05_cleo/cleo_common.R), and CHECKED against module 05's saved network (max |z difference| <= 1e-8 on
#     the Fisher-z scale, else E560), so pcor_real / pcor_identity are module 05's single-sample networks.
#   * Both arms are refitted on the SAME n_boot metacell resamples (rows drawn with replacement; seed = global seed + the
#     sample's index in the sorted sample list, set once: the resample indices do not depend on the arm), each at its own
#     FIXED lambda and target. A resample with a constant feature, or a failed ridge fit in either arm, is a failed
#     refit: COUNTED; more than 10 % failed -> E559 (no silent loss).
# Per pair (edges.tsv.gz; module 05's pair order = the upper triangle of the selected features, one row per call):
#   delta_pcor = pcor_real - pcor_identity (full data); se_delta_z = bootstrap SD of z_real - z_identity (z = atanh pcor);
#   ci_lo / ci_hi = 2.5 / 97.5 % percentiles of the bootstrap delta pcor; ci_excludes_0; v_real / v_identity = each
#   arm's bootstrap variance of z (equal to a single-arm bootstrap with the same seed: the resamples are shared);
#   prior_pair (real prior), edge type; called / strict_called of each arm's module 05 CALLED single-sample network
#   (called_edges.tsv.gz of single_<s>, or ridge_<s> in a 1-sample group; global_fdr strict_called, local_p the strict
#   filter, as module 05 reads it).
# summary.tsv: per pair set (all pairs | pairs called in either arm, per call) x prior pair (all | prior | non_prior) x
#   edge type (all | strict | TF-enhancer | enhancer-gene | other): pairs, CIs excluding 0 (up = the prior raises pcor,
#   down = lowers), their share, median / max |delta|, failed refits, n_boot, seed, lambdas, a, the module 05 check.
# Agreement between donors is NOT evidence here: every donor of a group shares the same prior and target, so their
# deltas agree by construction.
# ROUGH bootstrap p / q per pair: p_boot = 2 x min(share of resamples with delta <= 0, share
# with delta >= 0), bounded below by 1 / (n_boot_ok + 1) (= 1 / (n_boot + 1) when no refit failed) and above by 1;
# q_boot = Benjamini-Hochberg over every pair of the sample (the same in every call). ROUGH: metacells are not
# independent (they share neighbourhoods) and the percentile bootstrap is crude, so these are for ranking, not tests.
# The raw CI is kept. Each arm keeps its own tuned ridge lambda (no same-lambda columns).
# Module 05's single-sample network of an arm NOT BUILT (CLEO-W561 stub, prior floor; replaces the
# log-based "module 05 stopped" check): no refit; summary = one labelled row (status not_built_prior_floor + the
# reason), edges.tsv.gz written EMPTY with the reason (cleo_write_table). Columns: columns.tsv.
source(file.path(snakemake@scriptdir, "..", "05_cleo", "cleo_common.R"))   # module 05's fit functions (the same code)
source(file.path(snakemake@scriptdir, "ns_lib.R"))
sm <- snakemake; cleo_open_log(sm); p <- sm@params
grp <- sm@wildcards$group; smp <- sm@wildcards$sample; nset <- p$network_set
nb <- as.integer(p$n_boot); seed <- as.integer(p$seed); calls <- unlist(p$calls); G <- length(unlist(p$group_samples))
tol <- as.numeric(p$consistency_tol); m05_net <- p$m05_network
status <- vapply(c("real", "identity"), function(a) {
  f <- unlist(sm@input[[paste0("m05_edges_", a)]]); fc <- unlist(sm@input[[paste0("called_", a)]])
  st <- cleo_is_stub(f); sc <- vapply(fc, cleo_is_stub, TRUE)
  if (any(sc != st)) cleo_fail("E561", sprintf("%s %s arm: module 05's network %s and its calls disagree on being a W561 stub", smp, a, m05_net))
  if (st) ns_stub_label(cleo_stub_line(f)) else "ok" }, character(1))
cat(sprintf("Sample %s | group %s (%d sample(s)) | module 05 network %s | n_boot %d | seed %d (global seed + sorted sample index) | calls %s\n",
            smp, grp, G, m05_net, nb, seed, paste(calls, collapse = ", ")))
ftype <- ns_features(sm@input$features); feats <- names(ftype)

SCOLS <- ns_columns("prior_effect_sample_summary")
srow <- function(...) { x <- as.list(setNames(rep(NA, length(SCOLS)), SCOLS)); v <- list(...); x[names(v)] <- v; as.data.table(x) }
empty_edges <- function() { ec <- ns_columns("prior_effect_sample_edges"); as.data.table(setNames(replicate(length(ec), character(0), simplify = FALSE), ec)) }

if (any(status != "ok")) {
  why <- paste(sprintf("%s arm: %s", names(status)[status != "ok"], status[status != "ok"]), collapse = " | ")
  cat(sprintf("### CLEO WARNING W561: NOT COMPUTED: module 05's network %s was NOT BUILT (%s). A labelled row is written (status %s).\n", m05_net, why, CLEO_STUB_STATUS))
  ns_write(srow(network_set = nset, group = grp, sample = smp, n_samples_group = G, status = CLEO_STUB_STATUS, pair_set = "all_pairs",
                prior_pair = "all", edge_type = "all", n_boot = nb, seed = seed, m05_network = m05_net,
                note = paste(sprintf("not computed: module 05's network %s (%s) was NOT BUILT (CLEO-W561, prior floor; not '0 edges called'):", m05_net,
                                     if (startsWith(m05_net, "ridge_")) "the 1-sample group's ridge-only network" else "the single-sample network"), why)),
           sm@output$summary, "prior_effect_sample_summary", "internal: a labelled row is always written")
  ns_write(empty_edges(), sm@output$edges, "prior_effect_sample_edges",
           sprintf("not computed for %s in group %s: module 05's network %s was NOT BUILT, CLEO-W561 (%s)", smp, grp, m05_net, why))
  cleo_log_done(sm); quit(save = "no", status = 0)
}

Y <- read_feature_matrix(sm@input$matrix, features = feats, label = smp)
arm <- function(a) {
  lt <- fread(sm@input[[paste0("ridge_", a)]], sep = "\t")
  if (!identical(as.character(lt$sample[1]), smp)) cleo_fail("E557", sprintf("%s: the %s ridge file is for sample %s", smp, a, lt$sample[1]))
  st <- read_strength(sm@input[[paste0("strength_", a)]]); A <- read_prior_adjacency(sm@input[[paste0("prior_", a)]], feats)
  list(lam = lt$lambda_min[1], st = st, Q = target_for(st, A, S = covML(Y)))
}
R <- arm("real"); I <- arm("identity")
ut <- which(upper.tri(diag(ncol(Y))), arr.ind = TRUE)
zf <- function(Yx, a) { P <- fit_ridge(covML(Yx), a$lam, a$Q); if (is.null(P)) return(NULL); atanh(pmin(pmax(to_pcor(P)[ut], -0.999999), 0.999999)) }
zr <- zf(Y, R); zi <- zf(Y, I)
if (is.null(zr) || is.null(zi)) cleo_fail("E560", sprintf("%s: the full-data ridge fit failed (module 05 made it)", smp))
pk <- ns_key(feats[ut[, 1]], feats[ut[, 2]])
cat(sprintf("%d metacells x %d features (%d pairs) | real: lambda %.6g, target %s, a = %s | identity: lambda %.6g, target %s, a = %s\n",
            nrow(Y), ncol(Y), length(pk), R$lam, R$st$target_type, R$st$a, I$lam, I$st$target_type, I$st$a))

# ---- the full-data fits ARE module 05's single-sample networks (E560) ----------------------------------------------
dz <- c(real = NA_real_, identity = NA_real_)
for (a in c("real", "identity")) {
  m5 <- read_tsv_any(sm@input[[paste0("m05_edges_", a)]]); col <- p$m05_pcor_col
  if (!all(c("node_1", "node_2", col) %in% names(m5))) cleo_fail("E557", sprintf("%s %s: module 05's table lacks %s", smp, a, col))
  mk <- ns_key(m5$node_1, m5$node_2); m <- match(pk, mk)
  if (anyNA(m) || nrow(m5) != length(pk)) cleo_fail("E560", sprintf("%s %s: module 05's network has other pairs than this fit", smp, a))
  z5 <- atanh(pmin(pmax(m5[[col]][m], -0.999999), 0.999999))
  dz[a] <- max(abs((if (a == "real") zr else zi) - z5))
  cat(sprintf("CHECK [%s]: max |z - atanh(pcor of module 05's %s)| = %.3g (tolerance %.0e) -> %s\n", a, m05_net, dz[a], tol,
              if (dz[a] <= tol) "OK" else "DIFFERENT"))
  if (!(dz[a] <= tol)) cleo_fail("E560", sprintf("%s %s arm: max |z difference| %.3g > %g", smp, a, dz[a], tol))
}

# ---- paired bootstrap: the same resample indices in both arms -------------------------------------------------------
t0 <- Sys.time()
set.seed(seed); D <- matrix(NA_real_, nb, nrow(ut)); DZ <- D; ZR <- D; ZI <- D; fails <- 0L
for (b in seq_len(nb)) {                     # the same sequence of sample.int() calls as module 11's single-arm bootstrap
  Yb <- Y[sample.int(nrow(Y), replace = TRUE), , drop = FALSE]
  sds <- apply(Yb, 2, sd)
  if (any(!is.finite(sds) | sds < 1e-8)) { fails <- fails + 1L; next }
  Yb <- scale(Yb); a <- zf(Yb, R); i <- zf(Yb, I); if (is.null(a) || is.null(i)) { fails <- fails + 1L; next }
  DZ[b, ] <- a - i; D[b, ] <- tanh(a) - tanh(i); ZR[b, ] <- a; ZI[b, ] <- i
}
cleo_log_count("paired bootstrap refits failed", n = sprintf("%d / %d", fails, nb))
cat(sprintf("Bootstrap: %d refits x 2 arms in %.1f s\n", nb, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
if (fails > 0.1 * nb) cleo_fail("E559", sprintf("%s (group %s): %d of %d paired bootstrap refits failed (> 10 %%)", smp, grp, fails, nb))
qs <- function(M, pr) apply(M, 2, quantile, pr, na.rm = TRUE, names = FALSE)

pri <- ns_prior(sm@input$prior_real, ftype)
t1 <- unname(ftype[feats[ut[, 1]]]); t2 <- unname(ftype[feats[ut[, 2]]]); et <- ns_edge_type6(t1, t2)
base <- data.table(network_set = nset, group = grp, sample = smp, node_1 = feats[ut[, 1]], node_2 = feats[ut[, 2]],
                   type_1 = t1, type_2 = t2, edge_type = et, edge_class = ns_edge_class(et), strict_type = ns_edge_class(et) == "direct_regulatory",
                   prior_pair = pk %in% pri$pk,
                   pcor_real = tanh(zr), pcor_identity = tanh(zi))
base[, `:=`(delta_pcor = pcor_real - pcor_identity, se_delta_z = apply(DZ, 2, sd, na.rm = TRUE),
            ci_lo = qs(D, 0.025), ci_hi = qs(D, 0.975), v_real = apply(ZR, 2, var, na.rm = TRUE),
            v_identity = apply(ZI, 2, var, na.rm = TRUE), n_boot_ok = nb - fails)]
base[, ci_excludes_0 := ci_lo > 0 | ci_hi < 0]
# ROUGH two-sided bootstrap p and BH q (see the header): share of the n_boot_ok resamples with delta <= 0 / >= 0
n_ok <- nb - fails
le <- colSums(D <= 0, na.rm = TRUE) / n_ok; ge <- colSums(D >= 0, na.rm = TRUE) / n_ok
base[, p_boot := pmin(1, pmax(2 * pmin(le, ge), 1 / (n_ok + 1)))]
base[, q_boot := stats::p.adjust(p_boot, method = "BH")]

# ---- called status of each arm's module 05 called single-sample network (every call) --------------------------------
cs <- list()
for (a in c("real", "identity")) {
  fs <- unlist(sm@input[[paste0("called_", a)]])
  if (length(fs) != length(calls)) cleo_fail("E901", sprintf("%s %s: %d called files for %d calls", smp, a, length(fs), length(calls)))
  for (j in seq_along(calls)) {
    ce <- ns_called_edges(fs[j], ftype, sprintf("%s/%s %s %s", grp, a, m05_net, calls[j]), calls[j], m05_net)
    ap <- list(pcor = setNames(tanh(if (a == "real") zr else zi), pk))
    ns_check_called(ce, ap, sprintf("%s/%s %s %s", grp, a, m05_net, calls[j]))      # called pcor = this fit (1e-9), E557
    cs[[paste(a, calls[j])]] <- list(all = pk %in% ce$pk, strict = pk %in% ce[strict_called == TRUE, pk])
  }
}
E <- rbindlist(lapply(calls, function(cc) {
  x <- copy(base)
  x[, `:=`(call = cc, called_real = cs[[paste("real", cc)]]$all, strict_called_real = cs[[paste("real", cc)]]$strict,
           called_identity = cs[[paste("identity", cc)]]$all, strict_called_identity = cs[[paste("identity", cc)]]$strict)]
  x
}))
setcolorder(E, ns_columns("prior_effect_sample_edges"))

# ---- per-sample summary ----------------------------------------------------------------------------------------------
summ_rows <- function(sel, pair_set, cc) {
  out <- list()
  # edge_type strata: all | strict (= the direct regulatory pairs) | the 6 pair types | the 3 classes
  for (pp in c("all", "prior", "non_prior")) for (ety in c("all", "strict", NS_EDGE_TYPES6, NS_EDGE_CLASSES)) {
    k <- sel & (pp == "all" | (pp == "prior") == base$prior_pair) &
         (ety == "all" | (ety == "strict" & base$strict_type) | base$edge_type == ety | base$edge_class == ety)
    n <- sum(k); ex <- base$ci_excludes_0[k]; d <- base$delta_pcor[k]
    out[[length(out) + 1]] <- srow(
      network_set = nset, group = grp, sample = smp, n_samples_group = G, status = "ok", pair_set = pair_set, call = cc,
      prior_pair = pp, edge_type = ety, pairs = n, ci_excludes_0 = sum(ex, na.rm = TRUE),
      ci_excludes_0_up = sum(ex & base$ci_lo[k] > 0, na.rm = TRUE), ci_excludes_0_down = sum(ex & base$ci_hi[k] < 0, na.rm = TRUE),
      share_ci_excludes_0 = if (n) sum(ex, na.rm = TRUE) / n else NA_real_,
      median_abs_delta = if (n) as.numeric(median(abs(d))) else NA_real_, max_abs_delta = if (n) max(abs(d)) else NA_real_,
      n_p_boot_le_0.05 = sum(base$p_boot[k] <= 0.05), n_q_boot_le_0.05 = sum(base$q_boot[k] <= 0.05),
      n_q_boot_le_0.1 = sum(base$q_boot[k] <= 0.1),
      n_boot = nb, n_boot_failed = fails, seed = seed, n_metacells = nrow(Y), n_features = ncol(Y),
      lambda_real = R$lam, lambda_identity = I$lam, a_real = as.numeric(R$st$a),
      max_abs_dz_module05_real = dz[["real"]], max_abs_dz_module05_identity = dz[["identity"]], m05_network = m05_net)
  }
  rbindlist(out)
}
S <- summ_rows(rep(TRUE, nrow(base)), "all_pairs", NA_character_)
for (cc in calls) S <- rbind(S, summ_rows(cs[[paste("real", cc)]]$all | cs[[paste("identity", cc)]]$all, "called_either_arm", cc))
cat("Summary (all pairs):\n")
print(S[pair_set == "all_pairs" & (prior_pair == "all" | edge_type == "all"),
        .(prior_pair, edge_type, pairs, ci_excludes_0, ci_excludes_0_up, ci_excludes_0_down, median_abs_delta = signif(median_abs_delta, 3))])
cleo_log_count("pairs with a 95 % CI of delta pcor excluding 0", before = nrow(base), after = sum(base$ci_excludes_0, na.rm = TRUE))
ns_write(S, sm@output$summary, "prior_effect_sample_summary", "internal: a computed sample always has rows")
ns_write(E, sm@output$edges, "prior_effect_sample_edges", sprintf("no feature pair for %s (fewer than 2 features)", smp))
cleo_log_done(sm)
