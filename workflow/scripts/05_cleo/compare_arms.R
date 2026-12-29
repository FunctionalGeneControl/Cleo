# cleo_compare_arms — the 2 x 2 table of ONE group: prior arm {real, data-only
# (identity; daie if listed)} x fit {single-sample ridge, fused}. Everything is computed; the report trims later.
# Sections of arms_summary.tsv (long table, compare_lib.R):
#   arm_settings      chosen a, target type, lambda per sample (prior_strength.yaml, ridge files via the sample summaries)
#   edges_2x2         edges per cut: single = each sample's single-sample network (+ median / min / max over samples);
#                     fused = each sample's fused network, the group AVERAGE and the CONSENSUS network
#   fusion_gain_loss  the fused AVERAGE vs the single-sample networks of the same arm: in the average but in no single
#                     network; in >= 1 single network but not in the average; in every single network (same sign) but
#                     not in the average. "in >= 1 single network" is the UNION of the donors: it grows with the group
#                     size (labelled SIZE-DEPENDENT in the detail column); the per-donor fusion_effect
#                     (each donor fused vs itself single) is the size-fair view
#   fusion_effect     per donor (cleo_fusion_effect): gained / lost / Jaccard / pcor distances, fused vs single
#   arm_overlap       real vs data-only (every pair of prior arms): average networks, and each sample's single networks
#                     (shared, same sign, Jaccard)
#   prior_enrichment  P(kept | REAL prior pair) / P(kept | other pair), for every network of every arm. In the data-only
#                     arm the prior never enters the fit, so this is the unbiased check of the prior.
#   replication       separately fitted samples (cleo_replicate_edges): all-N row and the pairwise rows, per arm
# 1-sample groups: fused = ridge-only (the same fit as the single-sample network), no replication (detail column).
# If cleo.arms.single_sample is false, the single-sample sections are left out (NOTE).
# Comparisons on the CALLED networks, never P cuts: every edge set is a network of cleo_call_network
# (fused_<s>, average, consensus, single_<s>; a 1-sample group: ridge_<s> for all of them), per call of the run
# (fdr0.15; local_p p0.5 / p0.9 = the old P > cut sets exactly) and edge set (full | strict = the strict network: its
# own call in global_fdr). Column `cut` -> `call` + `edge_set`. prior_enrichment for strict: among strict-type pairs.
# removed_by_floor: global_fdr = n_floored of the call's summary.tsv (W511); local_p = the saved floor at P > cut (as before).
source(file.path(snakemake@scriptdir, "cleo_common.R"))
source(file.path(snakemake@scriptdir, "compare_lib.R"))
sm <- snakemake; cleo_open_log(sm)
p <- sm@params
grp <- sm@wildcards$group; priors <- unlist(p$priors); smps <- unlist(p$samples); G <- length(smps)
calls <- calls_of(sm); cf <- called_files(sm); single <- isTRUE(p$single_sample)
by_prior <- function(x) setNames(as.list(unlist(x)), priors)
gedges <- by_prior(sm@input$group_edges); strengths <- by_prior(sm@input$strengths)
repl <- if (G >= 2) by_prior(sm@input$replication) else list()
fus <- if (single) by_prior(sm@input$fusion_effect) else list()
sedges <- if (single) split(unlist(sm@input$sample_edges), rep(priors, each = G)) else list()
rp <- real_prior_keys(sm@input$real_prior)
cat(sprintf("Group %s | %d sample(s): %s | prior arms: %s | single-sample arm: %s | real prior pairs: %d\n", grp, G,
            paste(smps, collapse = ", "), paste(priors, collapse = ", "), single, length(rp) / 2))
if (!single) cat("NOTE   cleo.arms.single_sample is false: the single-sample sections are left out.\n")
L <- list(); ES <- "full"; add <- function(...) L[[length(L) + 1]] <<- lrow(grp, ..., edge_set = ES)
gmode <- if (G >= 2) "fused" else "ridge_only (1-sample group: the same fit as the single-sample network)"

NET <- new.env()   # called sign vector of every (prior, fit, network, call, edge set)
put <- function(pr, fit, nm, cc, k) assign(paste(pr, fit, nm, cc, ES, sep = "\r"), k, envir = NET)
net <- function(pr, fit, nm, cc) get(paste(pr, fit, nm, cc, ES, sep = "\r"), envir = NET)
called_r <- function(pr, fit, s, cc) { nm <- net_of(fit, s, G); read_called(called_path(cf, grp, pr, nm, cc), cc, nm, allow_stub = TRUE) }
called <- function(pr, fit, s, cc) { r <- called_r(pr, fit, s, cc)
  if (isTRUE(r$stub)) cleo_fail("E561", sprintf("%s %s %s, call %s: the call is a W561 stub but the network's own table is not", pr, fit, s, cc))
  r[[ES]] }
# NOT-BUILT single-sample networks (CLEO-W561 stub, prior floor): per arm the samples and their labels. They
# get rows with value NA and the label in `detail`, and are EXCLUDED from every summary over samples (never an empty network).
STUB <- setNames(lapply(priors, function(pr) character(0)), priors); STUB_LAB <- STUB
stub_det <- function(pr) if (length(STUB[[pr]])) sprintf("; NOT BUILT, EXCLUDED (CLEO-W561 prior floor): %s", paste(STUB[[pr]], collapse = ", ")) else ""
universe <- function(d) if (ES == "strict") strict_pair(d$type_1, d$type_2) else rep(TRUE, nrow(d))   # pairs the edge set can hold
# NOT-BUILT fused networks (CLEO-W561): a fused per-sample network fused_<s> (excluded from the
# group's average / consensus by cleo_build_network), the average / consensus when no donor is built, a 1-sample
# group's ridge_<s>. FNB[[prior]][[network]] = the label; their rows are NA + label, every summary over them says so.
FNB <- setNames(lapply(priors, function(pr) list()), priors)
fnb_lab <- function(pr, nm) { x <- FNB[[pr]][[nm]]; if (is.null(x)) "" else x }
excl_det <- function(pr) { d <- intersect(smps, names(FNB[[pr]]))
  if (G >= 2 && length(d)) sprintf("; built from %d of %d donors: %s NOT BUILT, EXCLUDED (CLEO-W561 prior floor, %s)", G - length(d), G,
                                   paste(d, collapse = ", "), CLEO_STUB_STATUS) else "" }
for (pr in priors) {
  st <- read_strength(strengths[[pr]])
  add("arm_settings", pr, "both", "group", NA, "a", as.numeric(st$a), sprintf("target %s; choice rule %s", st$target_type, st$choice_rule))
  gst <- cleo_is_stub(gedges[[pr]])          # no network of the group built (W561 group stub)
  ge <- if (gst) NULL else read_tsv_any(gedges[[pr]]); keys <- if (gst) character(0) else pair_key(ge); inr <- keys %in% rp
  for (cc in calls) for (ES in EDGE_SETS) {
    uv <- if (gst) logical(0) else universe(ge)
    for (nm in c(smps, "average", "consensus")) {
      r <- if (nm %in% smps) called_r(pr, "fused", nm, cc) else called_r(pr, nm, smps[1], cc)
      if (isTRUE(r$stub)) {                  # NOT BUILT: labelled NA rows, never an empty network
        FNB[[pr]][[nm]] <- stub_label(r); put(pr, "fused", nm, cc, NULL)
        add("edges_2x2", pr, "fused", nm, cc, "edges", NA, FNB[[pr]][[nm]])
        for (m in c("real_prior_edges", "real_prior_enrichment")) add("prior_enrichment", pr, "fused", nm, cc, m, NA, FNB[[pr]][[nm]])
        next
      }
      if (gst) cleo_fail("E561", sprintf("%s %s, call %s: the group table is a W561 stub but this called network is not", pr, nm, cc))
      k <- r[[ES]]; put(pr, "fused", nm, cc, k)
      if (length(setdiff(names(k), keys))) cleo_fail("E501", sprintf("%s %s: called pairs not in the group edge table", pr, nm))
      add("edges_2x2", pr, "fused", nm, cc, "edges", length(k), paste0(gmode, if (nm %in% c("average", "consensus")) excl_det(pr) else ""))
      kp <- keys %in% names(k)
      add("prior_enrichment", pr, "fused", nm, cc, "real_prior_edges", sum(kp & inr))
      add("prior_enrichment", pr, "fused", nm, cc, "real_prior_enrichment", mean(kp[inr & uv]) / mean(kp[!inr & uv]),
          if (ES == "strict") "P(kept | real prior pair) / P(kept | other pair), among strict-type pairs" else "P(kept | real prior pair) / P(kept | other pair)")
    }
  }
  ES <- "full"
  if (single) {
    for (i in seq_along(smps)) {
      s <- smps[i]; sfile <- sub("edges.tsv.gz$", "network_summary.tsv", sedges[[pr]][i])
      if (cleo_is_stub(sedges[[pr]][i])) {            # NOT BUILT (W561): labelled rows, excluded from the summaries below
        lab_s <- sprintf("%s: %s", CLEO_STUB_STATUS, sub("^# ", "", cleo_stub_line(sedges[[pr]][i])))
        STUB[[pr]] <- c(STUB[[pr]], s); STUB_LAB[[pr]] <- c(STUB_LAB[[pr]], lab_s)
        cat(sprintf("### CLEO WARNING W561 [%s]: single-sample network of %s NOT BUILT -> labelled rows, excluded from the summaries over samples\n", pr, s))
        sum_s <- cleo_read_stub_table(sfile, sep = "\t")
        add("arm_settings", pr, "single", s, NA, "lambda", sum_s$lambda[1], sprintf("n metacells %d, n features %d", sum_s$n_metacells[1], sum_s$n_features[1]))
        add("arm_settings", pr, "single", s, NA, "n_over_p", sum_s$n_metacells[1] / sum_s$n_features[1], "metacells / features (FS-4)")
        add("arm_settings", pr, "single", s, NA, "network_not_built", 1, lab_s)
        for (cc in calls) for (ES in EDGE_SETS) {
          r <- called_r(pr, "single", s, cc)
          if (!isTRUE(r$stub)) cleo_fail("E561", sprintf("%s single %s, call %s: the single-sample network is a W561 stub but its call is not", pr, s, cc))
          for (m in c("edges")) add("edges_2x2", pr, "single", s, cc, m, NA, lab_s)
          for (m in c("real_prior_edges", "real_prior_enrichment")) add("prior_enrichment", pr, "single", s, cc, m, NA, lab_s)
        }
        ES <- "full"; next
      }
      se <- read_tsv_any(sedges[[pr]][i]); sk <- pair_key(se); sinr <- sk %in% rp
      sum_s <- fread(sfile, sep = "\t")
      add("arm_settings", pr, "single", s, NA, "lambda", sum_s$lambda[1], sprintf("n metacells %d, n features %d", sum_s$n_metacells[1], sum_s$n_features[1]))
      add("arm_settings", pr, "single", s, NA, "n_over_p", sum_s$n_metacells[1] / sum_s$n_features[1], "metacells / features (FS-4)")
      for (cc in calls) for (ES in EDGE_SETS) {
        k <- called(pr, "single", s, cc); put(pr, "single", s, cc, k)
        if (length(setdiff(names(k), sk))) cleo_fail("E501", sprintf("%s single %s: called pairs not in the single-sample edge table", pr, s))
        add("edges_2x2", pr, "single", s, cc, "edges", length(k))
        kp <- sk %in% names(k); uv <- universe(se)
        add("prior_enrichment", pr, "single", s, cc, "real_prior_edges", sum(kp & sinr))
        add("prior_enrichment", pr, "single", s, cc, "real_prior_enrichment", mean(kp[sinr & uv]) / mean(kp[!sinr & uv]),
            if (ES == "strict") "P(kept | real prior pair) / P(kept | other pair), among strict-type pairs" else "P(kept | real prior pair) / P(kept | other pair)")
      }
      ES <- "full"
    }
    built <- setdiff(smps, STUB[[pr]]); nb <- length(built); sd_ <- stub_det(pr)
    for (cc in calls) for (ES in EDGE_SETS) {
      ns <- sapply(built, function(s) length(net(pr, "single", s, cc)))
      for (f in c("median", "min", "max")) add("edges_2x2", pr, "single", f, cc, "edges", if (nb) get(f)(ns) else NA,
                                               paste0(if (nb < G) sprintf("over the %d BUILT samples of the group", nb) else "over the samples of the group", sd_))
      av <- net(pr, "fused", "average", cc); sl <- lapply(built, function(s) net(pr, "single", s, cc))
      if (is.null(av)) {                    # the average NOT BUILT (W561): NA, labelled
        for (m in c("in_average_not_in_any_single", "in_any_single_not_in_average", "in_all_singles_same_sign_not_in_average"))
          add("fusion_gain_loss", pr, "fused_vs_single", "average", cc, m, NA, paste0(fnb_lab(pr, "average"), sd_))
        next
      }
      any_s <- unique(unlist(lapply(sl, names))); all_s <- if (nb) names(consensus_k(sl, nb)) else character(0)
      fx <- excl_det(pr)
      add("fusion_gain_loss", pr, "fused_vs_single", "average", cc, "in_average_not_in_any_single", length(setdiff(names(av), any_s)), sub("^; ", "", paste0(sd_, fx)))
      add("fusion_gain_loss", pr, "fused_vs_single", "average", cc, "in_any_single_not_in_average", length(setdiff(any_s, names(av))),
          sprintf("SIZE-DEPENDENT: 'any single' = the union of %d donors, grows with the group size; per-donor fusion_effect is size-fair%s%s", nb, sd_, fx))
      add("fusion_gain_loss", pr, "fused_vs_single", "average", cc, "in_all_singles_same_sign_not_in_average", length(setdiff(all_s, names(av))), sub("^; ", "", paste0(sd_, fx)))
    }
    ES <- "full"
    fe <- fread(fus[[pr]], sep = "\t")
    for (i in seq_len(nrow(fe))) for (m in c("edges_single", "edges_fused", "gained_by_fusion", "lost_by_fusion", "gained_prior", "lost_prior",
                                             "jaccard", "kept_same_sign_pct", "pcor_rms_diff", "pcor_max_abs_diff", "pcor_rel_frobenius", "pcor_r")) {
      ES <- fe$edge_set[i]; add("fusion_effect", pr, "fused_vs_single", fe$sample[i], fe$call[i], m, fe[[m]][i], fe$note[i]) }
    ES <- "full"
  }
  if (G >= 2) {
    rt <- fread(repl[[pr]], sep = "\t")
    for (i in seq_len(nrow(rt))) for (m in c("overlap", "same_sign", "expected_by_chance", "fold_over_chance", "p_overlap", "p_sign")) {
      ES <- rt$edge_set[i]; add("replication", pr, "single", rt$comparison[i], rt$call[i], m, rt[[m]][i], sprintf("edges %s; %s", rt$edges[i], rt$p_method[i])) }
    ES <- "full"
  }
}
if (G < 2) add("replication", NA, "single", "none", NA, "n_samples", G, "1-sample group: no replication possible")

# ---- real vs data-only (every pair of prior arms) ---------------------------------------------------------------------
if (length(priors) >= 2) {
  for (pp in combn(priors, 2, simplify = FALSE)) for (cc in calls) for (ES in EDGE_SETS) {
    lab <- paste(pp, collapse = " vs ")
    a1 <- net(pp[1], "fused", "average", cc); a2 <- net(pp[2], "fused", "average", cc)
    if (is.null(a1) || is.null(a2)) {       # an average NOT BUILT (W561): NA, labelled
      wl <- c(if (is.null(a1)) sprintf("%s arm: %s", pp[1], fnb_lab(pp[1], "average")), if (is.null(a2)) sprintf("%s arm: %s", pp[2], fnb_lab(pp[2], "average")))
      for (m in c("n_a", "n_b", "shared", "shared_same_sign", "jaccard")) add("arm_overlap", lab, "fused", "average", cc, m, NA, paste(wl, collapse = " | "))
    } else {
      o <- overlap(a1, a2)
      fx <- paste0(excl_det(pp[1]), excl_det(pp[2]))
      for (m in names(o)) add("arm_overlap", lab, "fused", "average", cc, m, o[[m]], paste0("n_a / n_b in the order of the arms", fx))
    }
    if (single) {
      js <- sapply(smps, function(s) {
        if (s %in% c(STUB[[pp[1]]], STUB[[pp[2]]])) {     # not built in one arm (W561): NA, labelled, excluded from the median
          wl <- c(STUB_LAB[[pp[1]]][STUB[[pp[1]]] == s], STUB_LAB[[pp[2]]][STUB[[pp[2]]] == s])
          for (m in c("n_a", "n_b", "shared", "shared_same_sign", "jaccard")) add("arm_overlap", lab, "single", s, cc, m, NA, paste(wl, collapse = " | "))
          return(NA_real_)
        }
        o <- overlap(net(pp[1], "single", s, cc), net(pp[2], "single", s, cc))
        for (m in names(o)) add("arm_overlap", lab, "single", s, cc, m, o[[m]])
        o[["jaccard"]] })
      nx <- sum(smps %in% c(STUB[[pp[1]]], STUB[[pp[2]]]))
      add("arm_overlap", lab, "single", "median", cc, "jaccard", if (nx) stats::median(js, na.rm = TRUE) else stats::median(js),
          if (nx) sprintf("over the %d samples built in both arms; %d NOT BUILT (CLEO-W561) excluded", G - nx, nx) else "over the samples of the group")
    }
  }
  ES <- "full"
} else add("arm_overlap", priors, "both", "none", NA, "n_arms", 1, "only one prior arm in cleo.arms.priors: no real vs data-only overlap")

# ---- prior floor + fused-average check (W510) ------------------------------------------------------
# Arm codes shown here: real = prior-informed, identity = data-only (daie = data-only, DAIE target); see ARM_LABEL.
# builtin_prior_pcor: the largest partial correlation the prior TARGET alone implies on a prior pair (the floor's
#   threshold; 0 for the data-only arms). Recomputed from the arm's strength file and the group edges' prior column:
#   target = a (D - A) + b I, so on a prior pair (i, j) the implied |pcor| is a / sqrt((a d_i + b)(a d_j + b))
#   (= builtin_prior_pcor() in cleo_common.R on the same A).
# removed_by_floor: average/consensus edges removed because |pcor| <= the prior's own pcor. global_fdr: n_floored of the
#   call's summary.tsv (cleo_call_network, W511); local_p: set to P = 0 by build_network.R at P > cut (W510), per network
#   (prior_floor_average / prior_floor_consensus; older files: the shared prior_floor flag).
# real_only_*: the real arm's AVERAGE vs each other arm's average (the data-only arm = the same fusion without the prior
# pull; each arm has its own lambda, so this is a practical check, not a controlled one): edges kept only with the real
# prior, how many of them are real prior pairs, and their median |pcor| next to the median of all kept average edges.
ARM_LABEL <- c(real = "prior-informed", identity = "data-only", daie = "data-only (DAIE)")
arm_lab <- function(pr) if (pr %in% names(ARM_LABEL)) sprintf("%s = %s", pr, ARM_LABEL[[pr]]) else pr
builtin_from_edges <- function(st, ge) {
  if (!identical(st$target_type, "prior") || as.numeric(st$a) == 0 || !any(ge$prior)) return(0)
  a <- as.numeric(st$a); b <- as.numeric(st$b)
  pe <- ge[ge$prior == TRUE]; deg <- table(c(pe$node_1, pe$node_2))
  max(a / sqrt((a * as.numeric(deg[pe$node_1]) + b) * (a * as.numeric(deg[pe$node_2]) + b)))
}
for (pr in priors) {
  if (cleo_is_stub(gedges[[pr]])) {          # group stub (W561): the same number, as cleo_build_network wrote it in its summary
    gsf <- sub("edges.tsv.gz$", "network_summary.tsv", gedges[[pr]]); ge <- NULL
    add("prior_floor", pr, "fused", "group", NA, "builtin_prior_pcor", cleo_group_summary(gsf)$table$builtin_prior_pcor[1],
        paste0(arm_lab(pr), "; the floor threshold: largest |pcor| the prior target alone implies on a prior pair (from network_summary.tsv: the group's networks are NOT BUILT, CLEO-W561)"))
  } else {
    ge <- read_tsv_any(gedges[[pr]])
    add("prior_floor", pr, "fused", "group", NA, "builtin_prior_pcor", builtin_from_edges(read_strength(strengths[[pr]]), ge),
        paste0(arm_lab(pr), "; the floor threshold: largest |pcor| the prior target alone implies on a prior pair"))
  }
  for (cc in calls) for (nm in c("average", "consensus")) {
    csf <- called_path(cf, grp, pr, net_of(nm, smps[1], G), cc, "summary.tsv")
    if (cleo_is_stub(csf)) { add("prior_floor", pr, "fused", nm, cc, "removed_by_floor", NA, paste0(arm_lab(pr), "; ", stub_label(list(stub_line = cleo_stub_line(csf))))); next }
    cs <- fread(csf, sep = "\t")
    if (cs$mode[1] %in% c("perm_noprior", "perm_block")) {   # the call floors prior pairs of every network (n_floored)
      v <- cs$n_floored[1]
    } else if (cs$mode[1] == "global_fdr") {
      v <- if (G >= 2) cs$n_floored[1] else NA
    } else {
      raw <- paste0("p_nonnull_", nm, "_raw"); fl <- paste0("prior_floor_", nm)
      if (!fl %in% names(ge)) fl <- "prior_floor"
      v <- if (all(c(fl, raw) %in% names(ge))) sum(ge[[fl]] & ge[[raw]] > cs$threshold[1]) else NA
    }
    add("prior_floor", pr, "fused", nm, cc, "removed_by_floor", v,
        paste0(arm_lab(pr), "; ", if (G >= 2) "|pcor| <= built-in prior pcor: P set to 0 (W510)" else "1-sample group: no average, no floor"))
  }
}
if ("real" %in% priors && length(priors) >= 2) {
  ger <- if (cleo_is_stub(gedges[["real"]])) NULL else read_tsv_any(gedges[["real"]])
  w <- if (is.null(ger)) numeric(0) else setNames(abs(ger$pcor_average), pair_key(ger))
  for (other in setdiff(priors, "real")) for (cc in calls) for (ES in EDGE_SETS) {
    av_r <- net("real", "fused", "average", cc); av_o <- net(other, "fused", "average", cc)
    lab <- paste("real vs", other); ll <- paste0(arm_lab("real"), " vs ", arm_lab(other))
    if (is.null(av_r) || is.null(av_o)) {   # an average NOT BUILT (W561): NA, labelled
      wl <- paste(c(if (is.null(av_r)) sprintf("real arm: %s", fnb_lab("real", "average")), if (is.null(av_o)) sprintf("%s arm: %s", other, fnb_lab(other, "average"))), collapse = " | ")
      for (m in c("real_only_edges", "real_only_prior_edges", "real_only_prior_median_abs_pcor", "real_all_median_abs_pcor"))
        add("prior_floor", lab, "fused", "average", cc, m, NA, paste0(wl, "; ", ll))
      next
    }
    only <- setdiff(names(av_r), names(av_o)); onlyp <- intersect(only, rp)
    add("prior_floor", lab, "fused", "average", cc, "real_only_edges", length(only), ll)
    add("prior_floor", lab, "fused", "average", cc, "real_only_prior_edges", length(onlyp), paste0("kept only with the real prior AND a real prior pair; ", ll))
    add("prior_floor", lab, "fused", "average", cc, "real_only_prior_median_abs_pcor", if (length(onlyp)) stats::median(w[onlyp]) else NA,
        "compare with builtin_prior_pcor of the real arm: an edge near it is the most likely to be the prior's pull")
    add("prior_floor", lab, "fused", "average", cc, "real_all_median_abs_pcor", if (length(av_r)) stats::median(w[names(av_r)]) else NA,
        "all kept edges of the real average, for scale")
  }
  ES <- "full"
}

out <- rbindlist(L)
for (pr in priors) if (pr != "real" && "real" %in% priors) {
  a_real <- out[section == "arm_settings" & prior == "real" & metric == "a"]$value
  if (length(a_real) && a_real == 0) cat("NOTE   the real arm chose a = 0: its networks equal the data-only (identity) arm's.\n")
}
cat(sprintf("%d rows; sections: %s\n", nrow(out), paste(unique(out$section), collapse = ", ")))
print(out[section %in% c("arm_settings", "edges_2x2", "fusion_gain_loss", "arm_overlap") & (is.na(call) | call == calls[1]) & edge_set == "full"], digits = 4)
fwrite(out, sm@output[[1]], sep = "\t", na = "NA")
cleo_log_done(sm)
