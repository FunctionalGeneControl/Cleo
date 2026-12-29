# cleo_call_network — CALL one network from a saved all-pairs edge table. Nothing is refitted: the
# partial correlations come from edges.tsv.gz of cleo_build_network (per-sample fused, average, consensus) or
# cleo_build_sample_network (single-sample); call_lib.R has the rules and their reasons.
#   global_fdr (cleo.calling.mode, default): fdrtool on ALL pairs of THIS network -> local FDR; called = the largest set
#              of pairs with P(non-null) > lfdr_cut, taken in order of lfdr, whose MEAN lfdr (the estimated network FDR)
#              <= network_fdr (call_mean_lfdr; Sun & Cai 2007, Efron 2007). fdrtool's q-value is reported, not used.
#              average / consensus: then the prior floor, as W510 does for P cuts (|pcor_average| <= built-in prior pcor
#              -> removed, counted, W511). consensus = called (each sample's own fit and call) with the same sign in >= k
#              samples (cleo.consensus_min_samples: all | majority | k).
#              E511 (invariants): no called edge with P(non-null) <= lfdr_cut or |pcor| <= built-in prior pcor; the rule's
#              selection has mean lfdr <= network_fdr. An empty called network is written with W512 (cleo_write_table:
#              a "# CLEO: this step ran; 0 rows passed (...)" line, then the header).
#   local_p  : called = SAVED P(non-null) > the cut (the old rule, incl. the saved prior floor and consensus): the called
#              set is checked against the network rule's own count at that cut (network_summary.tsv, E514).
# In both modes the refitted null must reproduce the saved P(non-null) (E514), node types come from the features table
# (E512) and the strict eGRN (enhancer <-> TF / gene) is flagged; PageRank runs on the strict network (all node types).
# STRICT NETWORK: global_fdr gives it its OWN call (call_strict): among the strict edges of
# the full called set, the same mean-lfdr rule -> realised_fdr_strict <= network_fdr (E511); consensus = each member's
# strict call, the same sign in >= k members, inside the full consensus with its sign. called_edges.tsv.gz gets the
# column strict_called (TRUE = in the strict network); PageRank runs on it. local_p: the strict network stays the strict
# filter of the P-cut network (no strict_called column; called_edges.tsv.gz and pagerank.tsv byte-identical).
# Outputs: called_edges.tsv.gz (called pairs only, strict flag), pagerank.tsv (every feature), summary.tsv (one row;
# consensus: realised_fdr = the HIGHEST member realised FDR + every member's value, call_summary_row in call_lib.R; a
# member with 0 called edges is "<member>:0_edges_called_excluded", left out of the max / mean, logged MEMBER EXCLUDED).
# Generic: params$spec names the columns (rule pattern in workflow/rules/05_cleo.smk, cleo_call_network).
source(file.path(snakemake@scriptdir, "cleo_common.R"))
source(file.path(snakemake@scriptdir, "call_lib.R"))
sm <- snakemake; cleo_open_log(sm)
p <- sm@params; sp <- p$spec
net <- sm@wildcards$network; mode <- p$mode; thr <- as.numeric(p$threshold)
lfdr_cut <- as.numeric(p$lfdr_cut); margin <- as.numeric(p$safety_margin); damping <- as.numeric(p$damping)
PERM_MODES <- c("perm_noprior", "perm_block")      # perm_block = the block-null direct call as its own call (block_null.downstream)
if (!mode %in% c(PERM_MODES, "global_fdr", "local_p")) cleo_fail("E901", sprintf("unknown calling mode '%s'", mode))
if (!sp$kind %in% c("sample", "average", "consensus")) cleo_fail("E901", sprintf("unknown network kind '%s'", sp$kind))
lab <- sprintf("%s/%s %s", sm@wildcards$group, sm@wildcards$prior, net)
cat(sprintf("PARAM  network %s (kind %s) | mode %s | %s %s | lfdr_cut %s | safety_margin %s | PageRank damping %s\n",
            lab, sp$kind, mode, if (mode == "global_fdr") "estimated network FDR (mean lfdr) <=" else if (mode %in% PERM_MODES) "permutation FDR (no-prior null) <=" else "P >", thr, lfdr_cut,
            margin, damping))

# ---- NOT-BUILT network (CLEO-W561 stub, every network kind): passed through, labelled ------
# Which networks are not built is read from the network_summary.tsv of the network's table (cleo_group_summary): a
# single-sample stub; a group table whose fused donor(s) failed the prior floor (status not_built_prior_floor, the reason
# in not_built_reason; their edge columns are NA); or a group stub (no network of the group built: a 1-sample group's
# ridge_<s>, or every fused donor -> also the average and consensus). A not-built donor of a group whose average /
# consensus IS built is EXCLUDED from it below (members).
ftype <- call_node_types(sm@input$features); feats <- names(ftype)
gsum <- cleo_group_summary(sm@input$summary)
edge_stub <- cleo_is_stub(sm@input$edges)
# perm modes: the build steps never write a W561 stub or exclude a donor, so none may arrive here
if (mode %in% PERM_MODES && (edge_stub || gsum$stub || length(gsum$not_built)))
  cleo_fail("E561", sprintf("%s: a W561 not-built network reached a %s call; perm_noprior builds every network (the table is from another calling mode or an older run: rerun cleo_build_network / cleo_build_sample_network)", lab, mode))
if (edge_stub != gsum$stub) cleo_fail("E561", sprintf("%s: the edge table %s a W561 stub but its network_summary.tsv %s (%s, %s)", lab,
                                                      if (edge_stub) "is" else "is not", if (gsum$stub) "is" else "is not", sm@input$edges, sm@input$summary))
this_nb <- sp$summary_network %in% gsum$not_built
if (edge_stub && !this_nb) cleo_fail("E561", sprintf("%s: the edge table is a W561 stub but network_summary.tsv does not list network '%s' as not built", lab, sp$summary_network))
if (this_nb && !edge_stub && sp$kind == "sample" && !"not_built_reason" %in% names(gsum$table))
  cleo_fail("E561", sprintf("%s: network_summary.tsv says not built but the single-sample edge table is not a W561 stub", lab))
if (this_nb) {
  sl <- if ("not_built_reason" %in% names(gsum$table)) cleo_floor_stub_line(cleo_group_reason(gsum, sp$summary_network, sm@input$summary)) else
    cleo_stub_line(sm@input$edges)        # a single-sample stub: its own first line (unchanged)
  bar <- strrep("#", 118)
  cat(sprintf("\n%s\n###  CLEO WARNING W561: NETWORK NOT BUILT -> NOT CALLED: %s, call %s\n###  %s\n###  Stub outputs written (0 edge rows, same first line, status %s). This is NOT \"0 edges called\".\n%s\n\n",
              bar, lab, sm@wildcards$call, sub("^# ", "", sl), CLEO_STUB_STATUS, bar))
  cleo_warn("W561", sprintf("%s, call %s: the %s network was not built (prior floor); stub passed through", lab, sm@wildcards$call, sp$kind))
  ce <- data.table(network = character(0), node_1 = character(0), node_2 = character(0), type_1 = character(0), type_2 = character(0),
                   edge_type = character(0), strict = logical(0), prior = logical(0), pcor = numeric(0), p_nonnull = numeric(0),
                   lfdr = numeric(0), qval = numeric(0))
  if (mode == "global_fdr") { ce[, strict_called := logical(0)]; setcolorder(ce, c("network", "node_1", "node_2", "type_1", "type_2", "edge_type", "strict", "strict_called")) }
  cleo_write_stub(ce, sm@output$edges, sl)
  cleo_write_stub(data.table(network = character(0), node = character(0), node_type = character(0), pagerank = numeric(0),
                             degree = numeric(0), strength = numeric(0)), sm@output$pagerank, sl)
  na_row <- call_summary_row(logical(0), logical(0), character(0), numeric(0), numeric(0), NA_integer_, NA_real_, "network_fit")
  na_row[, names(na_row) := lapply(.SD, function(x) x[NA_integer_])]          # every value NA: nothing was called
  ss <- cbind(data.table(group = sm@wildcards$group, prior = sm@wildcards$prior, call = sm@wildcards$call, mode = mode, threshold = thr,
                         network = net, kind = sp$kind, n_samples = max(1L, length(unlist(sp$members))), k = NA_integer_), na_row,
              data.table(n_floored = NA_integer_, min_abs_pcor = NA_real_, builtin_prior_pcor = NA_real_, n_below_margin_cut = NA_integer_,
                         status = CLEO_STUB_STATUS))
  cleo_write_stub(ss, sm@output$summary, sl)
  cleo_log_count(sprintf("%s: NOT CALLED (W561 stub, network not built)", lab), n = 0)
  cleo_log_done(sm)
  quit(save = "no", status = 0)
}

# ---- inputs ------------------------------------------------------------------------------------------------------
e <- read_tsv_any(sm@input$edges)
members <- unlist(sp$members)
# members NOT BUILT (fused donors that failed the prior floor): EXCLUDED; the average / consensus columns
# were made from the built donors only (build_network.R), k = cleo.consensus_min_samples over them
excl <- intersect(members, gsum$not_built)
if (length(excl)) {
  members <- setdiff(members, excl)
  if (!length(members)) cleo_fail("E561", sprintf("%s: every member is not built but the network is not a stub", lab))
  for (s in excl) cat(sprintf("MEMBER EXCLUDED [%s]: member %s NOT BUILT (CLEO-W561, prior floor): left out of this %s network, listed as %s:%s\n",
                              lab, s, sp$kind, s, CLEO_STUB_EXCLUDED))
}
need <- if (mode %in% PERM_MODES) c("node_1", "node_2", "prior", sp$pcor_col, if (sp$kind == "consensus") paste0("pcor_", members)) else   # no P columns (9b)
  c("node_1", "node_2", "prior", sp$pcor_col, sp$p_col, sp$p_raw_col,
    if (sp$kind == "consensus") c(paste0("pcor_", members), paste0("p_nonnull_", members)))
miss <- setdiff(need, names(e))
if (length(miss)) cleo_fail("E513", sprintf("%s: %s lacks column(s) %s", lab, sm@input$edges, paste(miss, collapse = ", ")))
na <- need[vapply(need, function(cn) anyNA(e[[cn]]), TRUE)]
if (length(na)) cleo_fail("E513", sprintf("%s: NA values in column(s) %s", lab, paste(na, collapse = ", ")))
if (any(e$node_1 == e$node_2)) cleo_fail("E513", sprintf("%s: self pairs in the edge table", lab))
if (anyDuplicated(paste(pmin(e$node_1, e$node_2), pmax(e$node_1, e$node_2))))
  cleo_fail("E513", sprintf("%s: a pair is listed twice", lab))
ty <- call_edge_types(e$node_1, e$node_2, ftype, e$type_1, e$type_2, lab)     # every node typed first (E512)
np <- length(feats) * (length(feats) - 1) / 2
if (nrow(e) != np) cleo_fail("E513", sprintf("%s: %d pairs, but %d features give %d (the null is fitted on ALL pairs)", lab, nrow(e), length(feats), np))

st <- read_strength(sm@input$strength)
A <- read_prior_adjacency(sm@input$prior, feats)
bi <- builtin_prior_pcor(target_for(st, A, S = diag(length(feats))), A)   # = cleo_build_network.R (daie: diagonal, 0)
cat(sprintf("Prior arm %s: target %s a = %g | built-in prior pcor %.4f\n", sm@wildcards$prior, st$target_type, as.numeric(st$a), bi))
if (mode %in% PERM_MODES) source(file.path(sm@scriptdir, "call_perm.R"))   # the no-prior permutation call; ends the script

# ---- call --------------------------------------------------------------------------------------------------------
w <- e[[sp$pcor_col]]
n_floored <- 0L; cons <- NULL; cons_s <- NULL; mem <- NULL; k <- NA_integer_
if (sp$kind != "consensus") {
  fit <- call_fdr_fit(w)                     # this network's own null on ALL pairs
  call_check_refit(fit$p, e[[sp$p_raw_col]], lab)
  cat(sprintf("Null fit [%s]: %d pairs, eta0 %.3f\n", lab, length(w), fit$eta0))
  lfdr <- fit$lfdr; qval <- fit$qval; eta0 <- fit$eta0; basis <- "network_fit"
} else {                                     # no fit of the average here: the consensus uses its members' own fits
  ck <- consensus_k(p$consensus_min_samples, length(members), sm@wildcards$group); k <- ck$k
  cat(sprintf("CONSENSUS k [%s]: same sign in >= %d of %d samples (cleo.consensus_min_samples = %s)\n", lab, k, length(members), ck$spec))
  Wm <- sapply(members, function(s) e[[paste0("pcor_", s)]]); Ps <- sapply(members, function(s) e[[paste0("p_nonnull_", s)]])
  if (mode == "global_fdr") {
    Cm <- matrix(FALSE, nrow(Wm), ncol(Wm), dimnames = dimnames(Wm)); CSm <- Cm; Lm <- Qm <- Cm * NA_real_
    for (s in members) {
      ml <- paste(lab, "member", s)
      f <- call_fdr_fit(Wm[, s]); call_check_refit(f$p, Ps[, s], ml)
      Cm[, s] <- call_mean_lfdr(f$lfdr, Wm[, s], e$node_1, e$node_2, thr, lfdr_cut)$keep
      Lm[, s] <- f$lfdr; Qm[, s] <- f$qval
      call_check_realised(f$lfdr, Cm[, s], thr, ml)
      call_safety(Wm[, s], 1 - f$lfdr, Cm[, s], bi, lfdr_cut, margin, ml)
      ss <- call_strict(f$lfdr, Wm[, s], e$node_1, e$node_2, Cm[, s], ty$strict, thr, lfdr_cut)   # the member's STRICT call
      CSm[, s] <- ss$keep
      cat(sprintf("STRICT [%s]: %d strict edges in the called set; strict call (mean lfdr <= %s): %d\n", ml, ss$n_candidates, thr, sum(ss$keep)))
      call_check_realised(f$lfdr, CSm[, s], thr, paste(ml, "strict"))
    }
    cons_s <- call_consensus(CSm, Wm, Lm, Qm, k)   # strict consensus: each member's strict call, same sign in >= k
  } else {
    Lm <- 1 - Ps; Qm <- matrix(NA_real_, nrow(Ps), ncol(Ps), dimnames = dimnames(Ps)); Cm <- Ps > thr
    CSm <- Cm & ty$strict                    # local_p: a member's strict network = its strict filter (unchanged)
  }
  cons <- call_consensus(Cm, Wm, Lm, Qm, k)
  if (mode == "local_p") {
    # the saved consensus must be the one this k gives (catches a consensus_min_samples changed after the build)
    if (!identical(cons$in_consensus, e[[sp$p_raw_col]] > thr))
      cleo_fail("E514", sprintf("%s: the saved consensus (%s > %s: %d) is not the one k = %d gives (%d)", lab, sp$p_raw_col, thr,
                                sum(e[[sp$p_raw_col]] > thr), k, sum(cons$in_consensus)))
    lfdr <- 1 - e[[sp$p_raw_col]]; qval <- rep(NA_real_, nrow(e)); eta0 <- NA_real_
  } else {
    lfdr <- cons$lfdr; qval <- cons$qval; eta0 <- NA_real_
  }
  basis <- "consensus_kth_member"
  mem <- call_member_fdr(Cm, Lm, ty$strict, CSm)  # each member's realised FDR (mean lfdr of ITS called / strict called edges)
  cat(sprintf("MEMBER FDR [%s]: %s | strict %s\n", lab, paste(sprintf("%s %s (%d edges)", mem$name, signif(mem$fdr, 4), mem$n), collapse = ", "),
              paste(sprintf("%s %s (%d edges)", mem$name, signif(mem$fdr_strict, 4), mem$n_strict), collapse = ", ")))
  call_zero_members(mem, lab, thr)          # 0-edge members: excluded from the max / mean, said so
  cat(sprintf("CONSENSUS [%s]: %d edges before the prior floor; sign conflicts (both signs >= k) %d\n", lab, sum(cons$in_consensus), sum(cons$sign_conflict)))
}
if (mode == "global_fdr") {
  if (sp$kind == "consensus") {
    keep <- cons$in_consensus
  } else {
    sel <- call_mean_lfdr(lfdr, w, e$node_1, e$node_2, thr, lfdr_cut); keep <- sel$keep
    cat(sprintf("CALL   [%s]: %d pairs with P(non-null) > %s; largest set by lfdr with mean lfdr <= %s: %d edges\n",
                lab, sel$n_eligible, lfdr_cut, thr, sum(keep)))
    call_check_realised(lfdr, keep, thr, lab)
  }
  if (isTRUE(sp$floor)) {
    # prior floor (as W510 in cleo_build_network.R): the average is made after fusion and can keep edges weaker than
    # the prior's own pcor; they are removed from the average / consensus network and counted
    fl <- keep & abs(w) <= bi; n_floored <- sum(fl); keep <- keep & !fl
    cat(sprintf("PRIOR FLOOR [%s, network FDR <= %s]: |pcor| <= built-in prior pcor %.4f -> removed %d\n", lab, thr, bi, n_floored))
    if (n_floored > 0) cleo_warn("W511", sprintf("%s: %d called edge(s) (network FDR <= %s) weaker than the prior's own pcor (%.4f) removed", lab, n_floored, thr, bi))
  }
  # ---- the STRICT network: its own mean-lfdr call inside the (floored) full called set ----
  if (sp$kind == "consensus") {
    # each member's strict call, same sign in >= k members; kept only where the FULL consensus keeps the pair with the
    # SAME sign (so strict <= full; differs from the plain strict consensus only after the prior floor or a sign tie)
    keep_strict <- keep & ty$strict & cons_s$in_consensus & cons_s$consensus_sign == cons$consensus_sign
    cat(sprintf("STRICT [%s]: strict consensus (same sign in >= %d member strict calls) %d; inside the full consensus with its sign: %d\n",
                lab, k, sum(cons_s$in_consensus), sum(keep_strict)))
  } else {
    ss <- call_strict(lfdr, w, e$node_1, e$node_2, keep, ty$strict, thr, lfdr_cut); keep_strict <- ss$keep
    cat(sprintf("STRICT [%s]: %d strict edges in the called set; strict call (largest set by lfdr with mean lfdr <= %s): %d\n",
                lab, ss$n_candidates, thr, sum(keep_strict)))
    call_check_realised(lfdr, keep_strict, thr, paste(lab, "strict"))
  }
  if (any(keep) && !any(keep_strict))
    cat(sprintf("NOTE   [%s]: the strict network is EMPTY (%d strict edges in the called set, none kept by the strict call)\n", lab, sum(keep & ty$strict)))
  if (!any(keep))
    cleo_warn("W512", sprintf("%s: no edge is called at an estimated network FDR <= %s%s; an EMPTY network is written (called_edges.tsv.gz = a \"# CLEO: this step ran; 0 rows passed\" line + the header, every node with degree 0 in pagerank.tsv, n_called 0)",
                              lab, thr, if (sp$kind == "consensus") sprintf(" in >= %d member(s) with the same sign", k) else ""))
} else {
  keep <- e[[sp$p_col]] > thr                # SAVED P (average / consensus: incl. the saved prior floor)
  sn <- fread(sm@input$summary, sep = "\t")
  ref <- sn[network == sp$summary_network & abs(cut - thr) < 1e-12]
  if (nrow(ref) != 1) cleo_fail("E514", sprintf("%s: network_summary.tsv has no single row for network '%s' at cut %s", lab, sp$summary_network, thr))
  if (ref$edges != sum(keep)) cleo_fail("E514", sprintf("%s: %d edges at P > %s, network_summary.tsv says %d", lab, sum(keep), thr, ref$edges))
  cat(sprintf("LOCAL_P [%s, P > %s]: %d edges = network_summary.tsv %d\n", lab, thr, sum(keep), ref$edges))
  keep_strict <- keep & ty$strict            # local_p: the strict network = the strict filter (unchanged)
}
sf <- call_safety(w, 1 - lfdr, keep, bi, lfdr_cut, margin, lab, check_p = mode == "global_fdr")

# ---- outputs -----------------------------------------------------------------------------------------------------
out <- data.table(network = net, node_1 = e$node_1, node_2 = e$node_2, type_1 = ty$type_1, type_2 = ty$type_2,
                  edge_type = ty$edge_type, strict = ty$strict, prior = as.logical(e$prior), pcor = w,
                  p_nonnull = e[[sp$p_col]], lfdr = lfdr, qval = qval)
if (mode == "global_fdr") out[, strict_called := keep_strict]   # after `strict`, before `prior`
setcolorder(out, intersect(c("network", "node_1", "node_2", "type_1", "type_2", "edge_type", "strict", "strict_called"), names(out)))
if (!is.null(cons)) out[, `:=`(consensus_sign = cons$consensus_sign, n_samples_called = cons$n_samples_called,
                               n_samples_called_opposite = cons$n_samples_called_opposite, sign_conflict = cons$sign_conflict, k = k)]
if (!is.null(cons))   # the readers use consensus_sign; how often the average's sign differs (log only)
  cat(sprintf("CONSENSUS SIGN [%s]: %d of %d called edge(s) have sign(pcor_average) != consensus_sign (downstream readers use consensus_sign)\n",
              lab, sum(keep & sign(w) != cons$consensus_sign), sum(keep)))
out <- out[keep][order(-abs(pcor))]
why_empty <- if (mode == "global_fdr" && n_floored > 0)
  sprintf("all %d edges called at an estimated network FDR <= %s were removed by the prior floor (|pcor| <= built-in prior pcor), CLEO-W511 / CLEO-W512", n_floored, thr) else
  if (mode == "global_fdr")
  sprintf("no edge called at an estimated network FDR (mean lfdr) <= %s among pairs with P(non-null) > %s%s, CLEO-W512",
          thr, lfdr_cut, if (sp$kind == "consensus") sprintf(" with the same sign in >= %d member(s)", k) else "") else
  sprintf("no pair with saved P(non-null) > %s", thr)
cleo_write_table(out, sm@output$edges, why_empty, sep = "\t")   # 0 rows: "# CLEO: this step ran; 0 rows passed (...)"

s <- if (mode == "global_fdr") out[strict_called == TRUE] else out[strict == TRUE]   # PageRank on the strict network
pr <- call_pagerank(s$node_1, s$node_2, s$pcor, feats, unname(ftype[feats]), damping)
pr <- cbind(data.table(network = net), pr)[order(-pagerank)]
fwrite(pr, sm@output$pagerank, sep = "\t")

summ <- cbind(data.table(group = sm@wildcards$group, prior = sm@wildcards$prior, call = sm@wildcards$call, mode = mode,
                         threshold = thr, network = net, kind = sp$kind, n_samples = max(1L, length(members)), k = k),
              call_summary_row(keep, ty$strict, ty$edge_type, lfdr, qval, nrow(e), eta0, basis, members = mem, keep_strict = keep_strict),
              data.table(n_floored = n_floored, min_abs_pcor = sf$min_abs_pcor, builtin_prior_pcor = bi,
                         n_below_margin_cut = sf$n_below_margin))
if (length(excl) && sp$kind == "consensus")   # the not-built members, after the built ones
  for (cn in c("member_realised_fdr", "member_realised_fdr_strict"))
    set(summ, j = cn, value = paste(c(summ[[cn]], sprintf("%s:%s", excl, CLEO_STUB_EXCLUDED)), collapse = ";"))
# realised_fdr(_strict) <= network_fdr for EVERY network kind (consensus: the highest member value), E511 invariant
if (mode == "global_fdr") for (cn in c("realised_fdr", "realised_fdr_strict")) {
  v <- summ[[cn]]
  if (!is.na(v) && v > thr + CALL_REALISED_TOL) cleo_fail("E511", sprintf("%s: %s %.4f exceeds network_fdr %s", lab, cn, v, thr))
}
print(summ, digits = 4)
fwrite(summ, sm@output$summary, sep = "\t")
cleo_log_count(sprintf("%s: called edges (strict network)", lab), n = sprintf("%d (%d)", sum(keep), nrow(s)))
cleo_log_done(sm)
