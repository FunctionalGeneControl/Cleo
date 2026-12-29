# cleo_fusion_effect — per DONOR (sample): how much fusion changed its network.
# For every sample of the group, its FUSED per-sample network (pcor_<sample> / p_nonnull_<sample> of the group network,
# cleo_build_network) is compared with its SINGLE-SAMPLE network (cleo_build_sample_network: same sample, same lambda,
# same target, no fusion; the reviewer's suggestion: compare a sample with itself, never the group average with
# per-sample networks).
#   per call : edges single / fused, kept (in both), gained by fusion (fused only), lost by fusion (single only),
#              Jaccard, same sign among the kept, gained / lost split by prior and non-prior pairs
#              (gained_prior / lost_prior = pairs of the REAL prior in EVERY arm, as compare_arms / compare_groups do;
#              the arm's own flag is FALSE everywhere in the identity arm, which made them always 0)
#   distances (cut-free, every pair): RMS and largest |pcor_fused - pcor_single|, relative Frobenius distance
#              ||pcor_fused - pcor_single||_F / ||pcor_single||_F (off-diagonal), Pearson r of the two pcor vectors
# 1-sample groups have no fusion (the group network IS the single-sample fit): all differences are 0 (note column).
# Pairs are matched by feature NAME.
# Comparisons on the CALLED networks: the per-call counts use the called networks of
# cleo_call_network (fused_<sample> vs single_<sample>; a 1-sample group: ridge_<sample> on both sides), every call of
# the run (fdr0.15; local_p p0.5 / p0.9 = the old P > cut sets exactly) and both edge sets (full, strict = the strict
# network). Column `cut` -> `call` + `edge_set`. The distances still use every pair of the saved edge tables.
source(file.path(snakemake@scriptdir, "cleo_common.R"))
source(file.path(snakemake@scriptdir, "compare_lib.R"))
sm <- snakemake; cleo_open_log(sm)
calls <- calls_of(sm); cf <- called_files(sm)
smps <- unlist(sm@params$samples); G <- length(smps); grp <- sm@wildcards$group; prior <- sm@wildcards$prior
# a donor's FUSED network (fused_<s>; a 1-sample group: ridge_<s>) can be NOT BUILT (CLEO-W561,
# prior floor), as its single-sample network can: then the donor's rows are NA with the label(s) in note, never 0 edges.
gsum <- cleo_group_summary(sm@input$group_summary)       # the group table may be a W561 stub (no network of the group built)
ge <- if (gsum$stub) NULL else read_tsv_any(sm@input$group_edges)
mode <- gsum$table$mode[1]
sn <- setNames(unlist(sm@input$sample_edges), smps)
gk <- if (is.null(ge)) character(0) else paste(ge$node_1, ge$node_2, sep = "|")
rp <- real_prior_keys(sm@input$real_prior)
rows <- list()
rc <- function(fit, s, cc, allow_stub = FALSE) { nm <- net_of(fit, s, G); read_called(called_path(cf, grp, prior, nm, cc), cc, nm, allow_stub = allow_stub) }
for (s in smps) {
  st_single <- cleo_is_stub(sn[[s]]); st_fused <- gsum$stub || s %in% gsum$not_built
  if (st_single || st_fused) {
    # NOT BUILT (CLEO-W561 stub, prior floor; fused networks too): one labelled row per call and edge set,
    # every number NA (never an empty network); compare_arms copies the label into its detail column
    labs <- c(if (st_single) sprintf("%s: %s", CLEO_STUB_STATUS, sub("^# ", "", cleo_stub_line(sn[[s]]))),
              if (st_fused) stub_label(rc("fused", s, calls[1], allow_stub = TRUE)))
    lab_s <- paste(unique(labs), collapse = " | ")
    cat(sprintf("### CLEO WARNING W561: %s network of %s NOT BUILT -> labelled NA rows: %s\n",
                paste(c(if (st_single) "single-sample", if (st_fused) "fused"), collapse = " and "), s, lab_s))
    for (cc in calls) {
      if (st_single && !isTRUE(rc("single", s, cc, allow_stub = TRUE)$stub)) cleo_fail("E561", sprintf("%s, call %s: the single-sample network is a W561 stub but its call is not", s, cc))
      if (st_fused && !isTRUE(rc("fused", s, cc, allow_stub = TRUE)$stub)) cleo_fail("E561", sprintf("%s, call %s: the fused network is not built (network_summary.tsv) but its call is not a W561 stub", s, cc))
      for (es in EDGE_SETS) rows[[length(rows) + 1]] <- data.table(group = grp, prior = prior, sample = s, group_size = G,
        group_mode = mode, call = cc, edge_set = es, edges_single = NA_integer_, edges_fused = NA_integer_, kept = NA_integer_,
        gained_by_fusion = NA_integer_, lost_by_fusion = NA_integer_, gained_prior = NA_integer_, lost_prior = NA_integer_,
        jaccard = NA_real_, kept_same_sign_pct = NA_real_, pcor_rms_diff = NA_real_, pcor_max_abs_diff = NA_real_,
        pcor_rel_frobenius = NA_real_, pcor_r = NA_real_, note = lab_s)
    }
    next
  }
  se <- read_tsv_any(sn[[s]]); m <- match(paste(se$node_1, se$node_2, sep = "|"), gk)
  if (anyNA(m) || nrow(se) != nrow(ge)) cleo_fail("E501", sprintf("%s: the feature pairs of the single-sample and the group network differ", s))
  wf <- ge[[paste0("pcor_", s)]][m]; pf <- ge[[paste0("p_nonnull_", s)]][m]
  ws <- se$pcor; ps <- se$p_nonnull; pr <- paste(se$node_1, se$node_2, sep = "|") %in% rp
  d <- wf - ws
  dist <- list(pcor_rms_diff = sqrt(mean(d^2)), pcor_max_abs_diff = max(abs(d)),
               pcor_rel_frobenius = sqrt(sum(d^2)) / sqrt(sum(ws^2)), pcor_r = if (sd(wf) > 0 && sd(ws) > 0) cor(wf, ws) else NA_real_)
  sk <- paste(se$node_1, se$node_2, sep = "|")
  for (cc in calls) for (es in EDGE_SETS) {
    cs <- rc("single", s, cc)[[es]]
    cfu <- rc("fused", s, cc)[[es]]
    if (length(setdiff(c(names(cs), names(cfu)), sk))) cleo_fail("E501", sprintf("%s: called pairs not in the edge tables", s))
    ks <- sk %in% names(cs); kf <- sk %in% names(cfu); both <- ks & kf
    rows[[length(rows) + 1]] <- data.table(group = grp, prior = prior, sample = s, group_size = G,
      group_mode = mode, call = cc, edge_set = es, edges_single = sum(ks), edges_fused = sum(kf), kept = sum(both),
      gained_by_fusion = sum(kf & !ks), lost_by_fusion = sum(ks & !kf),
      gained_prior = sum(kf & !ks & pr), lost_prior = sum(ks & !kf & pr),
      jaccard = if (sum(ks | kf)) sum(both) / sum(ks | kf) else NA_real_,
      kept_same_sign_pct = if (sum(both)) 100 * mean(sign(wf[both]) == sign(ws[both])) else NA_real_,
      pcor_rms_diff = dist$pcor_rms_diff, pcor_max_abs_diff = dist$pcor_max_abs_diff,
      pcor_rel_frobenius = dist$pcor_rel_frobenius, pcor_r = dist$pcor_r,
      note = if (G == 1) "1-sample group: no fusion (the group network is this single-sample fit)" else "")
  }
}
out <- rbindlist(rows)
print(out[, .(sample, call, edge_set, edges_single, edges_fused, gained_by_fusion, lost_by_fusion, jaccard, pcor_rms_diff, pcor_rel_frobenius, pcor_r)], digits = 4)
if (G == 1 && max(out$pcor_max_abs_diff, na.rm = TRUE) > 1e-10)
  cleo_fail("E901", sprintf("1-sample group: the group and single-sample networks differ by %.3g", max(out$pcor_max_abs_diff)))
fwrite(out, sm@output[[1]], sep = "\t")
cleo_log_done(sm)
