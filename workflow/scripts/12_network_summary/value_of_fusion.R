# ns_value_of_fusion / ns_var_value_of_fusion — VALUE OF FUSION of one group and prior arm on the CALLED networks
# (kept from module 11, recomputed on the FDR-called networks; per donor).
# Per donor s: its fused per-sample network (fused_<s>: the group fit, the donor's own precision matrix) vs its own
# single-sample network (single_<s>: ridge only, same lambda and target, no fusion), every call and edge set (full |
# strict). A donor is compared with ITSELF (never the group average with per-sample networks). Nothing refitted.
#   summary.tsv     one row per donor x call x edge set: edges single / fused, shared (same sign / sign flip), gained /
#                   lost by fusion (prior / non-prior pairs of the REAL prior, in every arm), Jaccard; gained edges that
#                   another donor's single-sample network already calls with the same sign ("borrowed" through fusion)
#                   or that no other donor calls; |pcor| of gained / lost edges in both fits; realised FDRs of both
#                   networks; cut-free distances between the two pcor vectors (every pair of the saved tables); the
#                   fusion penalty and CV loss of the group (fusion_cv.tsv) and the donor's ridge lambda / CV loss.
#                   heldout_*: the per-donor HELD-OUT fusion gain: from module 05's
#                   fusion_cv_per_sample.tsv (fit_fusion.R: each donor's held-out loss summed over the CV folds at the
#                   chosen penalty and at lambda_fusion = 0, same folds / targets / ridge lambdas), read as saved, never
#                   recomputed. Labelled NA (column note) when the file is not there: a run made in older versions.
#   recurrence.tsv  per call x edge set x k = 1..n: edges called with the same sign in >= k donors' single-sample
#                   networks vs in >= k donors' fused networks (gained / lost recurrence), next to the group average
#                   and consensus sizes.
#   edges.tsv.gz    one row per donor x call x pair called in either of its two networks (full; strict flags): class,
#                   both fits' saved pcor / P(non-null) and lfdr, other donors' single-sample calls with the same sign.
# 1-sample group: no fusion (its only network is ridge_<s>): one "not applicable" row per call and edge set; the
# recurrence and edge tables are written empty with the reason (cleo_write_table).
# Columns: columns.tsv (value_of_fusion_summary / _recurrence / _edges). Errors: E557.
source(file.path(snakemake@scriptdir, "ns_lib.R"))
sm <- snakemake; ns_open_log(sm); p <- sm@params
grp <- sm@wildcards$group; pr <- sm@wildcards$prior; nset <- p$network_set
smps <- unlist(p$samples); nets <- unlist(p$networks); calls <- unlist(p$calls); G <- length(smps)
cf <- ns_keyed(sm@input$called, p$called_keys, "called"); pf <- ns_keyed(sm@input$pairs, p$pairs_keys, "pairs")
ns_set_mode(calls)          # perm_noprior: q_perm_* instead of the fdrtool columns
ftype <- ns_features(sm@input$features)
pri <- ns_prior(sm@input$real_prior, ftype); pkeys <- pri$pk
cat(sprintf("Group %s (%s), prior arm %s | %d sample(s): %s | calls %s | real prior pairs %d\n", grp, nset, pr, G,
            paste(smps, collapse = ", "), paste(calls, collapse = ", "), length(pkeys)))
ridge <- rbindlist(lapply(unlist(sm@input$ridge), fread, sep = "\t"), fill = TRUE)
if (!setequal(ridge$sample, smps)) cleo_fail("E557", sprintf("%s: ridge tables are for %s, not %s", grp, paste(ridge$sample, collapse = ","), paste(smps, collapse = ",")))
ridge <- ridge[match(smps, sample)]
NOT_EMPTY <- function(what) sprintf("%s of group %s, arm %s: %s", what, grp, pr, "1-sample group, no fusion (the group network is this sample's single-sample fit, ridge_<sample>)")

if (G == 1) {
  s <- smps[1]
  cat(sprintf("NOTE   1-sample group: no fusion (the group network ridge_%s is the sample's single-sample fit): value of fusion not applicable.\n", s))
  cols <- ns_columns("value_of_fusion_summary")
  rows <- list()
  for (cc in calls) for (es in c("full", "strict")) {
    sf_ <- ns_get(cf, paste(pr, paste0("ridge_", s), cc, "summary.tsv", sep = "|"))
    nbr <- cleo_is_stub(sf_)                 # ridge_<s> NOT BUILT (W561 prior floor): labelled, never empty
    sr <- if (nbr) NULL else ns_summary_row(sf_, paste(grp, s, cc))
    x <- as.list(setNames(rep(NA, length(cols)), cols))
    x[c("network_set", "group", "prior", "n_samples_group", "sample", "call", "mode", "threshold", "edge_set", "applicable",
        "lambda_ridge_raw", "ridge_lambda_1se", "ridge_cv_min_mean_nll", "note")] <-
      list(nset, grp, pr, G, s, cc, if (nbr) NA_character_ else ns_col(sr, "mode", NA_character_), if (nbr) NA_real_ else ns_col(sr, "threshold"), es, FALSE,
           ridge$lambda_min[1], ridge$lambda_1se[1], ridge$min_mean_nll[1],
           paste0("1-sample group: no fusion (the group network is this sample's single-sample fit, ridge_<sample>); value of fusion not applicable",
                  if (nbr) paste0("; ridge network NOT BUILT: ", ns_stub_label(cleo_stub_line(sf_))) else ""))
    if ("network_status" %in% cols) x[["network_status"]] <- if (nbr) CLEO_STUB_STATUS else "built"
    rows[[length(rows) + 1]] <- as.data.table(x)
  }
  ns_write(rbindlist(rows), sm@output$summary, "value_of_fusion_summary", "internal: a 1-sample group has one row per call and edge set")
  ec <- ns_columns("value_of_fusion_recurrence"); ns_write(as.data.table(setNames(replicate(length(ec), character(0), simplify = FALSE), ec)),
                                                            sm@output$recurrence, "value_of_fusion_recurrence", NOT_EMPTY("recurrence"))
  ec <- ns_columns("value_of_fusion_edges"); ns_write(as.data.table(setNames(replicate(length(ec), character(0), simplify = FALSE), ec)),
                                                       sm@output$edges, "value_of_fusion_edges", NOT_EMPTY("edges"))
  cleo_log_done(sm); quit(save = "no", status = 0)
}

need <- c(paste0("fused_", smps), paste0("single_", smps), "average", "consensus")
if (length(setdiff(need, nets))) cleo_fail("E557", sprintf("%s: networks %s are not called for this group", grp, paste(setdiff(need, nets), collapse = ", ")))
fcv <- fread(sm@input$fusion_cv, sep = "\t")
if (!setequal(fcv$sample, smps)) cleo_fail("E557", sprintf("%s: fusion_cv.tsv is for %s, not %s", grp, paste(fcv$sample, collapse = ","), paste(smps, collapse = ",")))
fcv <- fcv[match(smps, sample)]
cat(sprintf("Fusion penalty %.6g | CV loss (summed over donors and folds) %.6g | %d evaluations, %d failed\n",
            fcv$lambda_fusion[1], fcv$cv_loss[1], fcv$n_evaluations[1], fcv$n_failed_evaluations[1]))
# per-donor held-out fusion gain (module 05 fit_fusion.R, fusion_cv_per_sample.tsv: rows fold = "all" are the sums over
# the folds). Not an input of the rule on purpose: it is written by the same job as fusion_cv.tsv (an input), and a run
# made in older versions has no such file -> labelled NA, never a rerun of the fusion fit.
gpath <- if (is.null(p$fusion_cv_per_sample)) "" else as.character(unlist(p$fusion_cv_per_sample))
held <- NULL; held_note <- NA_character_
if (length(gpath) == 1 && nzchar(gpath) && file.exists(gpath)) {
  gt <- fread(gpath, sep = "\t", colClasses = list(character = c("sample", "fold")))
  need_g <- c("sample", "fold", "n_heldout_metacells", "loss_fused", "loss_no_fusion", "gain", "gain_per_metacell", "lambda_fusion")
  if (!all(need_g %in% names(gt))) cleo_fail("E557", sprintf("%s: %s lacks column(s) %s", grp, gpath, paste(setdiff(need_g, names(gt)), collapse = ", ")))
  held <- gt[fold == "all"]
  if (!setequal(held$sample, smps) || anyDuplicated(held$sample))
    cleo_fail("E557", sprintf("%s: %s is for %s, not %s", grp, gpath, paste(held$sample, collapse = ","), paste(smps, collapse = ",")))
  if (any(abs(held$lambda_fusion - fcv$lambda_fusion[1]) > 1e-9 * abs(fcv$lambda_fusion[1])))
    cleo_fail("E557", sprintf("%s: %s has another fusion penalty than fusion_cv.tsv (the files come from different runs)", grp, gpath))
  held <- held[match(smps, sample)]
  cat("Per-donor held-out fusion gain (fusion_cv_per_sample.tsv, summed over the folds; gain = no fusion - fused):\n")
  print(held[, .(sample, n_heldout_metacells, loss_fused, loss_no_fusion, gain, gain_per_metacell)], digits = 6)
} else {
  held_note <- if (nset != "cleo")
    "heldout_*: not available for this network set (only module 05's fusion fit saves the per-donor held-out losses)" else
    "heldout_*: not available: this run has no fusion_cv_per_sample.tsv (fit_fusion.R before 28 Oct 2026 saved only the loss summed over donors and folds)"
  cat(sprintf("NOTE   %s.\n", held_note))
}
hv <- function(i, cn) if (is.null(held)) NA_real_ else as.numeric(held[[cn]][i])

tabs <- list()
tab_of <- function(src) {
  if (is.null(tabs[[src]])) { d <- ns_read(ns_get(pf, paste(pr, src, sep = "|"))); d[, .pk := ns_key(node_1, node_2)]; tabs[[src]] <<- d }
  tabs[[src]]
}
# NOT-BUILT single-sample networks (CLEO-W561 stub, prior floor): the donor gets labelled rows (every count
# NA, network_status not_built_prior_floor, the reason in note) and is EXCLUDED from recurrence and from the other
# donors' "borrowed" counts; never counted as an empty network.
STUB <- setNames(vapply(smps, function(s) { f <- ns_get(pf, paste(pr, s, sep = "|")); if (cleo_is_stub(f)) ns_stub_label(cleo_stub_line(f)) else "" }, ""), smps)
# a donor's FUSED network (fused_<s>) NOT BUILT (W561 prior floor; excluded from the group's
# average and consensus by module 05): its rows are labelled too, and it is left out of the recurrence; the average /
# consensus may be stubs themselves (every donor not built). Read from the called files (the stub first line).
cstub <- function(net) { f <- ns_get(cf, paste(pr, net, calls[1], "called_edges.tsv.gz", sep = "|")); if (cleo_is_stub(f)) ns_stub_label(cleo_stub_line(f)) else "" }
FSTUB <- setNames(vapply(smps, function(s) cstub(paste0("fused_", s)), ""), smps)
AGG <- c(average = cstub("average"), consensus = cstub("consensus"))
built_single <- smps[!nzchar(STUB)]; stubbed <- smps[nzchar(STUB)]; fstubbed <- smps[nzchar(FSTUB)]
built <- setdiff(built_single, fstubbed)     # both networks built: the donors of the recurrence and of the per-donor comparison
for (s in stubbed) cat(sprintf("### CLEO WARNING W561: single-sample network of %s NOT BUILT -> labelled rows, excluded from recurrence and borrowed counts: %s\n", s, STUB[[s]]))
for (s in fstubbed) cat(sprintf("### CLEO WARNING W561: fused network of %s NOT BUILT -> labelled rows, excluded from recurrence: %s\n", s, FSTUB[[s]]))
for (a in names(AGG)[nzchar(AGG)]) cat(sprintf("### CLEO WARNING W561: the group's %s network NOT BUILT -> edges_%s NA in the recurrence: %s\n", a, a, AGG[[a]]))
AP <- list(); CE <- list(); SU <- list()
for (s in smps) for (fam in c("fused", "single")) {
  if (fam == "single" && s %in% stubbed) next
  if (fam == "fused" && s %in% fstubbed) next
  net <- paste0(fam, "_", s); AP[[net]] <- ns_all_pairs(tab_of(ns_net_spec(net)$source), net, paste(grp, pr, net))
}
for (cc in calls) for (net in need) {
  lab <- sprintf("%s/%s %s %s", grp, pr, net, cc)
  st_net <- (startsWith(net, "single_") && sub("^single_", "", net) %in% stubbed) || (startsWith(net, "fused_") && sub("^fused_", "", net) %in% fstubbed) ||
            (net %in% names(AGG) && nzchar(AGG[[net]]))
  CE[[paste(net, cc)]] <- ns_called_edges(ns_get(cf, paste(pr, net, cc, "called_edges.tsv.gz", sep = "|")), ftype, lab, cc, net, allow_stub = st_net)
  if (st_net != nzchar(ns_stub_of(CE[[paste(net, cc)]])))
    cleo_fail("E561", sprintf("%s: the network and its call disagree on being a W561 stub (or the stub differs between calls)", lab))
  if (st_net) next
  SU[[paste(net, cc)]] <- ns_summary_row(ns_get(cf, paste(pr, net, cc, "summary.tsv", sep = "|")), lab)
  if (!is.null(AP[[net]])) ns_check_called(CE[[paste(net, cc)]], AP[[net]], lab)
}

S <- list(); R <- list(); E <- list()
for (i in seq_along(smps)) {
  s <- smps[i]; af <- AP[[paste0("fused_", s)]]; as_ <- AP[[paste0("single_", s)]]
  if (s %in% c(stubbed, fstubbed)) {
    fnb <- s %in% fstubbed
    for (cc in calls) for (es in c("full", "strict")) {
      sf <- SU[[paste0("fused_", s, " ", cc)]]
      S[[length(S) + 1]] <- ns_na_row("value_of_fusion_summary",
        network_set = nset, group = grp, prior = pr, n_samples_group = G, sample = s, call = cc, mode = if (fnb) NA_character_ else ns_col(sf, "mode", NA_character_),
        threshold = if (fnb) NA_real_ else ns_col(sf, "threshold"), edge_set = es, applicable = FALSE,
        edges_fused = if (fnb) NA_integer_ else nrow(ns_set(CE[[paste0("fused_", s, " ", cc)]], es)),
        realised_fdr_fused = if (fnb) NA_real_ else ns_realised(sf, es), eta0_fused = if (fnb) NA_real_ else ns_col(sf, "eta0"),
        lambda_ridge_raw = fcv$lambda_ridge_raw[i], lambda_ridge_scaled = fcv$lambda_ridge_scaled[i], lambda_fusion = fcv$lambda_fusion[i],
        fusion_cv_loss = fcv$cv_loss[i], fusion_n_evaluations = fcv$n_evaluations[i], fusion_n_failed_evaluations = fcv$n_failed_evaluations[i],
        ridge_lambda_1se = ridge$lambda_1se[i], ridge_cv_min_mean_nll = ridge$min_mean_nll[i],
        heldout_n_metacells = hv(i, "n_heldout_metacells"), heldout_loss_fused = hv(i, "loss_fused"),
        heldout_loss_no_fusion = hv(i, "loss_no_fusion"), heldout_fusion_gain = hv(i, "gain"),
        heldout_fusion_gain_per_metacell = hv(i, "gain_per_metacell"),
        note = paste(c(if (s %in% stubbed) sprintf("single-sample network NOT BUILT, donor excluded: %s", STUB[[s]]),
                       if (fnb) sprintf("fused network NOT BUILT (excluded from the group's average and consensus), donor excluded: %s", FSTUB[[s]]),
                       if (!is.na(held_note)) held_note), collapse = "; "),
        network_status = CLEO_STUB_STATUS)
    }
    next
  }
  if (!setequal(names(af$pcor), names(as_$pcor))) cleo_fail("E557", sprintf("%s/%s %s: the fused and single-sample tables have different pairs", grp, pr, s))
  d <- af$pcor - as_$pcor[names(af$pcor)]; ws <- as_$pcor[names(af$pcor)]
  dist <- list(pcor_r = if (sd(af$pcor) > 0 && sd(ws) > 0) cor(af$pcor, ws) else NA_real_,
               pcor_rel_frobenius = sqrt(sum(d^2)) / sqrt(sum(ws^2)), pcor_rms_diff = sqrt(mean(d^2)), pcor_max_abs_diff = max(abs(d)))
  for (cc in calls) {
    for (es in c("full", "strict")) {
      fu <- ns_set(CE[[paste0("fused_", s, " ", cc)]], es); si <- ns_set(CE[[paste0("single_", s, " ", cc)]], es)
      fs <- setNames(fu$sign, fu$pk); ss <- setNames(si$sign, si$pk)
      others <- lapply(setdiff(built_single, s), function(t) { x <- ns_set(CE[[paste0("single_", t, " ", cc)]], es); setNames(x$sign, x$pk) })
      n_other_same <- function(keys, sg) if (!length(keys)) integer(0) else
        as.integer(rowSums(matrix(vapply(others, function(o) !is.na(o[keys]) & o[keys] == sg, logical(length(keys))), nrow = length(keys))))
      sh <- intersect(fu$pk, si$pk); same <- sh[fs[sh] == ss[sh]]
      ga <- setdiff(fu$pk, si$pk); lo <- setdiff(si$pk, fu$pk); un <- length(union(fu$pk, si$pk))
      ga_o <- n_other_same(ga, fs[ga]); lo_o <- n_other_same(lo, ss[lo])
      sf <- SU[[paste0("fused_", s, " ", cc)]]; ssu <- SU[[paste0("single_", s, " ", cc)]]
      S[[length(S) + 1]] <- data.table(
        network_set = nset, group = grp, prior = pr, n_samples_group = G, sample = s, call = cc, mode = ns_col(sf, "mode", NA_character_),
        threshold = ns_col(sf, "threshold"), edge_set = es, applicable = TRUE,
        edges_single = nrow(si), edges_fused = nrow(fu), shared = length(sh), shared_same_sign = length(same), shared_sign_flip = length(sh) - length(same),
        gained_by_fusion = length(ga), lost_by_fusion = length(lo),
        jaccard_any_sign = if (un) length(sh) / un else NA_real_, jaccard_same_sign = if (un) length(same) / un else NA_real_,
        gained_prior = sum(ga %in% pkeys), lost_prior = sum(lo %in% pkeys), gained_nonprior = sum(!ga %in% pkeys), lost_nonprior = sum(!lo %in% pkeys),
        gained_in_other_single = sum(ga_o > 0), gained_in_no_other_single = sum(ga_o == 0), gained_other_singles_median = ns_med(ga_o),
        lost_in_other_single = sum(lo_o > 0),
        gained_same_sign_in_single_pcor = sum(sign(as_$pcor[ga]) == fs[ga]),
        gained_median_abs_pcor_single = ns_med(abs(as_$pcor[ga])), gained_median_abs_pcor_fused = ns_med(abs(af$pcor[ga])),
        lost_median_abs_pcor_single = ns_med(abs(as_$pcor[lo])), lost_median_abs_pcor_fused = ns_med(abs(af$pcor[lo])),
        realised_fdr_single = ns_realised(ssu, es), realised_fdr_fused = ns_realised(sf, es),
        eta0_single = ns_col(ssu, "eta0"), eta0_fused = ns_col(sf, "eta0"),
        pcor_r = dist$pcor_r, pcor_rel_frobenius = dist$pcor_rel_frobenius, pcor_rms_diff = dist$pcor_rms_diff, pcor_max_abs_diff = dist$pcor_max_abs_diff,
        lambda_ridge_raw = fcv$lambda_ridge_raw[i], lambda_ridge_scaled = fcv$lambda_ridge_scaled[i], lambda_fusion = fcv$lambda_fusion[i],
        fusion_cv_loss = fcv$cv_loss[i], fusion_n_evaluations = fcv$n_evaluations[i], fusion_n_failed_evaluations = fcv$n_failed_evaluations[i],
        ridge_lambda_1se = ridge$lambda_1se[i], ridge_cv_min_mean_nll = ridge$min_mean_nll[i],
        heldout_n_metacells = hv(i, "n_heldout_metacells"), heldout_loss_fused = hv(i, "loss_fused"),
        heldout_loss_no_fusion = hv(i, "loss_no_fusion"), heldout_fusion_gain = hv(i, "gain"),
        heldout_fusion_gain_per_metacell = hv(i, "gain_per_metacell"),
        note = ns_note(c(if (!is.na(held_note)) held_note,
                         if (!nrow(si)) sprintf("single-sample %s network EMPTY: 0 edges called (CLEO-W512 in module 05; a built network, not a missing one)", es),
                         if (!nrow(fu)) sprintf("fused %s network EMPTY: 0 edges called (CLEO-W512 in module 05)", es),
                         if (length(stubbed)) sprintf("borrowed counts over the built donors only (NOT BUILT, CLEO-W561: %s)", paste(stubbed, collapse = ", ")),
                         if (length(fstubbed)) sprintf("the group's average / consensus exclude the donor(s) whose fused network is NOT BUILT (CLEO-W561): %s", paste(fstubbed, collapse = ", ")))),
        network_status = "built")
    }
    # per-edge table of this donor and call (full networks)
    fu <- CE[[paste0("fused_", s, " ", cc)]]; si <- CE[[paste0("single_", s, " ", cc)]]; keys <- union(fu$pk, si$pk)
    if (length(keys)) {
      ab <- tstrsplit(keys, "|", fixed = TRUE); t1 <- unname(ftype[ab[[1]]]); t2 <- unname(ftype[ab[[2]]]); et <- ns_edge_type6(t1, t2)
      mf <- match(keys, fu$pk); ms <- match(keys, si$pk); inf <- !is.na(mf); ins <- !is.na(ms)
      sg <- ifelse(inf, fu$sign[mf], si$sign[ms])
      others <- lapply(setdiff(built_single, s), function(t) { x <- CE[[paste0("single_", t, " ", cc)]]; setNames(x$sign, x$pk) })
      no <- as.integer(rowSums(matrix(vapply(others, function(o) !is.na(o[keys]) & o[keys] == sg, logical(length(keys))), nrow = length(keys))))
      E[[length(E) + 1]] <- data.table(
        network_set = nset, group = grp, prior = pr, sample = s, call = cc, node_1 = ab[[1]], node_2 = ab[[2]], type_1 = t1, type_2 = t2,
        edge_type = et, edge_class = ns_edge_class(et), strict_type = ns_edge_class(et) == "direct_regulatory", prior_pair = keys %in% pkeys, in_single = ins, in_fused = inf,
        strict_called_single = ins & si$strict_called[ms] %in% TRUE, strict_called_fused = inf & fu$strict_called[mf] %in% TRUE,
        class = ifelse(inf & ins, ifelse(fu$sign[mf] == si$sign[ms], "shared_same_sign", "shared_sign_flip"), ifelse(inf, "gained", "lost")),
        pcor_single = unname(as_$pcor[keys]), pcor_fused = unname(af$pcor[keys]), delta_pcor = unname(af$pcor[keys] - as_$pcor[keys]),
        p_nonnull_single = unname(as_$p[keys]), p_nonnull_fused = unname(af$p[keys]), lfdr_single = si$lfdr[ms], lfdr_fused = fu$lfdr[mf],
        q_perm_single = unname(ns_qall(cf, pr, paste0("single_", s), cc)[keys]), q_perm_fused = unname(ns_qall(cf, pr, paste0("fused_", s), cc)[keys]),
        n_other_single_same_sign = no)
    }
  }
}
# recurrence over donors: same sign in >= k single-sample vs >= k fused networks
# (over the BUILT donors only, single AND fused, so both counts are on the same donors; k = 1..n built)
for (cc in calls) for (es in c("full", "strict")) {
  sig <- function(fam) lapply(built, function(s) { x <- ns_set(CE[[paste0(fam, "_", s, " ", cc)]], es); setNames(x$sign, x$pk) })
  rs <- ns_recurrence(sig("single")); rf <- ns_recurrence(sig("fused"))
  na_ <- if (nzchar(AGG[["average"]])) NA_integer_ else nrow(ns_set(CE[[paste("average", cc)]], es))
  nc <- if (nzchar(AGG[["consensus"]])) NA_integer_ else nrow(ns_set(CE[[paste("consensus", cc)]], es))
  for (k in seq_along(built)) {
    ks <- rs[pmax(n_pos, n_neg) >= k, pk]; kf <- rf[pmax(n_pos, n_neg) >= k, pk]
    R[[length(R) + 1]] <- data.table(network_set = nset, group = grp, prior = pr, n_samples_group = G, call = cc, edge_set = es, k = k,
                                     edges_single_ge_k = length(ks), edges_fused_ge_k = length(kf), shared_ge_k = length(intersect(ks, kf)),
                                     gained_ge_k = length(setdiff(kf, ks)), lost_ge_k = length(setdiff(ks, kf)),
                                     edges_average = na_, edges_consensus = nc, donors_not_built = paste(union(stubbed, fstubbed), collapse = ","))
  }
}
summ <- rbindlist(S); rec <- rbindlist(R)
edges <- if (length(E)) rbindlist(E) else { ec <- ns_columns("value_of_fusion_edges"); as.data.table(setNames(replicate(length(ec), character(0), simplify = FALSE), ec)) }
cat("Per donor (first call): edges single | fused | gained | lost | Jaccard | gained also in another donor's single network\n")
print(summ[call == calls[1], .(sample, edge_set, edges_single, edges_fused, gained_by_fusion, lost_by_fusion, jaccard_any_sign = signif(jaccard_any_sign, 3),
                                gained_in_other_single, fdr_single = signif(realised_fdr_single, 4), fdr_fused = signif(realised_fdr_fused, 4))])
cat("Recurrence (first call, full): edges in >= k donors, single vs fused\n")
if (nrow(rec)) print(rec[call == calls[1] & edge_set == "full", .(k, edges_single_ge_k, edges_fused_ge_k, gained_ge_k, lost_ge_k)]) else
  cat("(none: no donor has both its single-sample and fused networks built, CLEO-W561)\n")
cleo_log_count("summary rows", n = nrow(summ)); cleo_log_count("edge rows", n = nrow(edges))
ns_write(summ, sm@output$summary, "value_of_fusion_summary", "internal: a fused group always has rows")
ns_write(if (nrow(rec)) rec else as.data.table(setNames(replicate(length(ns_columns("value_of_fusion_recurrence")), character(0), simplify = FALSE), ns_columns("value_of_fusion_recurrence"))),
         sm@output$recurrence, "value_of_fusion_recurrence", sprintf("no donor of group %s, arm %s has both its single-sample and fused networks built (NOT BUILT, CLEO-W561 prior floor: single %s; fused %s)",
                                                                      grp, pr, if (length(stubbed)) paste(stubbed, collapse = ",") else "none", if (length(fstubbed)) paste(fstubbed, collapse = ",") else "none"))
ns_write(edges, sm@output$edges, "value_of_fusion_edges",
         sprintf("no edge is called in any donor's fused or single-sample network of group %s, arm %s (empty networks, CLEO-W512 in module 05)", grp, pr))
cleo_log_done(sm)
