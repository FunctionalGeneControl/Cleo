# cleo_prior_floor_warnings — the RUN-LEVEL list of networks that were NOT BUILT
# because the prior floor failed (CLEO-W561, the old hard stop CLEO-E510).
# Reads the network_summary.tsv of EVERY single-sample network of the run (module 05) and
# writes WARNINGS_prior_floor.tsv: one row per affected network (group x prior arm x sample) and failing P(non-null) cut,
# with the numbers that triggered it. ALWAYS written: with nothing affected it is a "# CLEO: this step ran; 0 rows passed
# (...)" line + the header, so its existence can be checked.
# Fix round 3: also the network_summary.tsv of every GROUP network (cleo_build_network):
# a donor's fused per-sample network (fused_<s>), a 1-sample group's ridge-only network (ridge_<s>), and an average /
# consensus left without built members (no failing cut of its own: one row, cut NA, the reason in message).
#   columns: network_set, network_type (single | fused | one_sample_group | average | consensus), group, prior_arm,
#   sample (NA for average / consensus), network (the called network: single_<s> (a 1-sample group's single-sample
#   network: ridge_<s>), fused_<s>, ridge_<s>, average, consensus), status (not_built_prior_floor), cut,
#   builtin_prior_pcor, weakest_kept_abs_pcor, edges_at_cut, n_failing_cuts, n_metacells, n_features, lambda, a,
#   target_type (these five: single-sample rows only; NA for group networks, whose summary does not carry them),
#   summary_file, message (the stub's own first line).
# A 1-sample group whose network fails appears twice when cleo.arms.single_sample is on: network_type single (its
# single-sample network file) and one_sample_group (the group's ridge-only network, the one that is called); same fit.
common <- file.path(snakemake@scriptdir, "..", "common")
suppressPackageStartupMessages({ library(data.table); library(yaml) })
source(file.path(common, "cleo_errors.R")); source(file.path(common, "cleo_log.R")); source(file.path(common, "cleo_tables.R"))
sm <- snakemake
con <- file(sm@log[[1]], open = "wt"); sink(con); sink(con, type = "message")
cleo_log_start(sm)
fs <- unlist(sm@input$summaries); keys <- unlist(sm@params$sample_keys); nets <- unlist(sm@params$networks); nset <- sm@params$network_set
if (length(fs) != length(keys) || length(fs) != length(nets)) cleo_fail("E901", sprintf("%d summaries, %d keys, %d networks", length(fs), length(keys), length(nets)))
rows <- list()
for (i in seq_along(fs)) {
  if (!cleo_is_stub(fs[i])) next
  kk <- strsplit(keys[i], "|", fixed = TRUE)[[1]]
  st <- cleo_read_stub_table(fs[i], sep = "\t")
  need <- c("cut", "edges", "min_abs_pcor", "builtin_prior_pcor", "prior_floor_ok", "n_metacells", "n_features", "lambda", "a", "target_type")
  if (!all(need %in% names(st))) cleo_fail("E561", sprintf("%s: a W561 stub summary without column(s) %s", fs[i], paste(setdiff(need, names(st)), collapse = ", ")))
  bad <- st[prior_floor_ok %in% c(FALSE, "FALSE")]
  if (!nrow(bad)) cleo_fail("E561", sprintf("%s: a W561 stub with no failing cut", fs[i]))
  rows[[length(rows) + 1]] <- data.table(
    network_set = nset, network_type = "single", group = kk[1], prior_arm = kk[2], sample = kk[3], network = nets[i], status = CLEO_STUB_STATUS,
    cut = bad$cut, builtin_prior_pcor = bad$builtin_prior_pcor, weakest_kept_abs_pcor = bad$min_abs_pcor, edges_at_cut = bad$edges,
    n_failing_cuts = nrow(bad), n_metacells = bad$n_metacells, n_features = bad$n_features, lambda = bad$lambda, a = bad$a,
    target_type = bad$target_type, summary_file = fs[i], message = sub("^# ", "", cleo_stub_line(fs[i])))
}
# ---- group networks ----
gfs <- unlist(sm@input$group_summaries); gkeys <- unlist(sm@params$group_keys)
if (length(gfs) != length(gkeys)) cleo_fail("E901", sprintf("%d group summaries, %d group keys", length(gfs), length(gkeys)))
for (i in seq_along(gfs)) {
  gs <- cleo_group_summary(gfs[i])
  if (!length(gs$not_built)) next
  kk <- strsplit(gkeys[i], "|", fixed = TRUE)[[1]]; d <- gs$table
  need <- c("network", "cut", "mode", "edges", "min_abs_pcor", "builtin_prior_pcor", "prior_floor_ok", "not_built_reason")
  if (!all(need %in% names(d))) cleo_fail("E561", sprintf("%s: a group summary with not-built networks lacks column(s) %s", gfs[i], paste(setdiff(need, names(d)), collapse = ", ")))
  ridge <- identical(unique(as.character(d$mode)), "ridge_only")
  nbs <- if (ridge) setdiff(gs$not_built, c("average", "consensus")) else gs$not_built   # 1-sample group: average / consensus are copies
  for (nm in nbs) {
    x <- d[as.character(network) == nm]; bad <- x[prior_floor_ok %in% c(FALSE, "FALSE")]
    agg <- nm %in% c("average", "consensus")
    if (!agg && !nrow(bad)) cleo_fail("E561", sprintf("%s: network %s is not built but has no failing cut", gfs[i], nm))
    if (agg) bad <- x[1][, `:=`(cut = NA_real_, min_abs_pcor = NA_real_, edges = NA_integer_)]
    rows[[length(rows) + 1]] <- data.table(
      network_set = nset, network_type = if (agg) nm else if (ridge) "one_sample_group" else "fused", group = kk[1], prior_arm = kk[2],
      sample = if (agg) NA_character_ else nm, network = if (agg) nm else paste0(if (ridge) "ridge_" else "fused_", nm), status = CLEO_STUB_STATUS,
      cut = bad$cut, builtin_prior_pcor = bad$builtin_prior_pcor, weakest_kept_abs_pcor = bad$min_abs_pcor, edges_at_cut = bad$edges,
      n_failing_cuts = if (agg) 0L else nrow(bad), n_metacells = NA_integer_, n_features = NA_integer_, lambda = NA_real_, a = NA_real_,
      target_type = NA_character_, summary_file = gfs[i], message = sub("^# ", "", cleo_floor_stub_line(cleo_group_reason(gs, nm, gfs[i]))))
  }
}
out <- rbindlist(rows)
bar <- strrep("#", 118)
if (nrow(out)) {
  nn <- uniqueN(out[, .(network_type, group, prior_arm, network)])
  cat(sprintf("\n%s\n###  CLEO WARNING W561: %d NETWORK(S) NOT BUILT (prior floor, CLEO-E510 condition) in %s\n", bar, nn, nset))
  for (i in seq_len(nrow(out))) cat(if (is.na(out$cut[i])) sprintf("###  %s | group %s | prior arm %s | %s: %s\n", out$network_type[i], out$group[i],
                                                                     out$prior_arm[i], out$network[i], out$message[i]) else
                                    sprintf("###  %s | group %s | prior arm %s | %s | P > %s: built-in prior pcor %.4f >= weakest kept |pcor| %.4f (%d edges)\n",
                                            out$network_type[i], out$group[i], out$prior_arm[i], out$network[i], out$cut[i], out$builtin_prior_pcor[i],
                                            out$weakest_kept_abs_pcor[i], as.integer(out$edges_at_cut[i])))
  cat(sprintf("###  These networks are EXCLUDED and LABELLED (status %s) everywhere downstream. NOT \"0 edges called\".\n%s\n\n", CLEO_STUB_STATUS, bar))
  cleo_warn("W561", sprintf("%d network(s) of %s not built (prior floor): %s", nn, nset,
                            paste(unique(sprintf("%s/%s/%s (%s)", out$group, out$prior_arm, out$network, out$network_type)), collapse = ", ")))
} else {
  cat(sprintf("No network hit the prior floor: all %d single-sample networks and every network of the %d group tables of %s were built (W561 never raised).\n",
              length(fs), length(gfs), nset))
}
cleo_write_table(if (nrow(out)) out else data.table(network_set = character(0), network_type = character(0), group = character(0), prior_arm = character(0), sample = character(0),
                                                    network = character(0), status = character(0), cut = numeric(0), builtin_prior_pcor = numeric(0),
                                                    weakest_kept_abs_pcor = numeric(0), edges_at_cut = integer(0), n_failing_cuts = integer(0),
                                                    n_metacells = integer(0), n_features = integer(0), lambda = numeric(0), a = numeric(0),
                                                    target_type = character(0), summary_file = character(0), message = character(0)),
                 sm@output[[1]], sprintf("CLEO-W561 never raised: all %d single-sample networks and every network of the %d group tables (fused per-sample, average, consensus, 1-sample groups) of %s were built; none hit the prior floor (CLEO-E510 condition)", length(fs), length(gfs), nset),
                 sep = "\t", na = "NA", quote = FALSE)
cleo_log_count("networks not built (W561)", n = if (nrow(out)) uniqueN(out[, .(network_type, group, prior_arm, network)]) else 0L)
cleo_log_done(sm)
