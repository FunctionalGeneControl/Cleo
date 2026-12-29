# Rule prior_seed_compare_networks (opt-in side target prior_seed_sensitivity_all).
# For every seed whose prior among the selected features differs from the main one (refit_plan.tsv refit = yes): the
# real-arm single-sample network of every sample of every group, refitted with that seed's prior by module 05's own
# scripts (rules prior_seed_tune_ridge / prior_seed_build_sample_network / prior_seed_call_network; main feature matrix,
# features and per-group prior strength), CALLED as the main run calls it, vs the main run's called network of the same
# fit: single_<sample> (fused group) or ridge_<sample> (1-sample group: the group's ridge-only network, the same fit).
# Per seed x group x sample x call x edge set (full | strict) x edge type (all | TF-enhancer | enhancer-gene | other):
#   n_ref, n_seed           called edges of the main network / the seed's
#   identical               pairs called in both with the SAME sign
#   sign_flips              pairs called in both with OPPOSITE signs
#   added / dropped         pairs called only with the seed / only in the main network
#   jaccard                 identical / (pairs called in either) = same-sign shared / union (NA when both are empty)
# strict = the strict network: strict_called in global_fdr (required, CLEO-E562 via cleo_called_signs),
# the strict filter in local_p. Edge sign = the pcor sign (no consensus network here).
# A W561 stub (network NOT BUILT, prior floor) on either side is EXCLUDED and LABELLED (status not_built_prior_floor,
# numbers NA), never counted as an empty network.
# A seed with an unchanged prior: ONE labelled row (status prior_identical_no_refit, the plan's reason).
# Also writes seed_sensitivity_summary.txt (the plain summary of the whole check + column definitions).

source(file.path(snakemake@scriptdir, "..", "05_cleo", "cleo_common.R"))       # log, errors, tables (rags2ridges env)
source(file.path(snakemake@scriptdir, "..", "common", "cleo_networks.R"))
sm <- snakemake; cleo_open_log(sm)
inp <- sm@input; p <- sm@params
seeds <- as.integer(unlist(p$seeds)); ref_seed <- as.integer(p$ref_seed)
keys <- as.character(unlist(p$net_keys)); calls <- as.character(unlist(p$calls))
plan <- fread(inp$plan, sep = "\t", colClasses = list(character = c("refit", "reason")))
if (!setequal(plan$seed, seeds)) cleo_fail("E901", sprintf("refit_plan.tsv lists seeds %s, the config %s", paste(plan$seed, collapse = ","), paste(seeds, collapse = ",")))
have <- c(as.character(unlist(inp$seed_called)), as.character(unlist(inp$main_called)),
          as.character(unlist(inp$seed_summary)), as.character(unlist(inp$main_summary)))
need_file <- function(f) { if (!f %in% have) cleo_fail("E901", sprintf("%s is not an input of this rule", f)); f }

# E584 (fix S2): the two networks must be the same kind of called table, on the same features: the main
# run's selected features (the refit uses them). Checked per pair: the same calling mode (the call summaries' mode),
# the same columns, both fitted on ALL selected features (the summaries' n_pairs = nF (nF - 1) / 2, as call_network.R
# E513 requires of the network it calls) and every called node a selected feature.
feat_tab <- fread(inp$features, sep = "\t", na.strings = c("", "NA"))
if (!"feature" %in% names(feat_tab)) cleo_fail("E584", sprintf("%s: no column feature", inp$features))
FEATS <- unique(as.character(feat_tab$feature)); N_PAIRS <- length(FEATS) * (length(FEATS) - 1) / 2
called_set <- function(f, call, network, label) {
  d <- cleo_read_table(f, sep = "\t")
  if (!all(c("node_1", "node_2", "edge_type", "pcor") %in% names(d))) cleo_fail("E584", sprintf("%s: not a called_edges table (columns %s)", f, paste(names(d), collapse = ", ")))
  out_f <- setdiff(unique(c(as.character(d$node_1), as.character(d$node_2))), FEATS)
  if (length(out_f)) cleo_fail("E584", sprintf("%s: %d called node(s) are not among the selected features %s (e.g. %s)", f, length(out_f), inp$features,
                                               paste(head(out_f, 5), collapse = ", ")))
  sg <- cleo_called_signs(d, call, network, label)
  data.table(pair = paste(pmin(d$node_1, d$node_2), pmax(d$node_1, d$node_2), sep = "|"), sign = sg$sign, strict = sg$strict,
             edge_type = as.character(d$edge_type), mode = rep(sg$mode, nrow(d)))
}
same_kind <- function(fm, fs) {     # E584: columns, calling mode and feature set of the two networks
  cm <- names(cleo_read_table(fm, sep = "\t")); cs <- names(cleo_read_table(fs, sep = "\t"))
  if (!identical(cm, cs)) cleo_fail("E584", sprintf("%s and %s have different columns (main: %s | seed: %s)", fm, fs, paste(cm, collapse = ","), paste(cs, collapse = ",")))
  sm_ <- lapply(c(main = fm, seed = fs), function(f) {
    sf <- need_file(file.path(dirname(f), "summary.tsv")); x <- fread(sf, sep = "\t")
    if (!all(c("mode", "n_pairs") %in% names(x)) || nrow(x) != 1) cleo_fail("E584", sprintf("%s: not a call summary (one row with mode, n_pairs)", sf))
    list(file = sf, mode = as.character(x$mode), n_pairs = as.numeric(x$n_pairs))
  })
  if (!identical(sm_$main$mode, sm_$seed$mode))
    cleo_fail("E584", sprintf("different calling modes: %s (%s) vs %s (%s)", sm_$main$file, sm_$main$mode, sm_$seed$file, sm_$seed$mode))
  for (x in sm_) if (!isTRUE(x$n_pairs == N_PAIRS))
    cleo_fail("E584", sprintf("%s: the network was fitted on %s pairs, but the %d selected features of %s give %s: it is not on the main run's feature set",
                              x$file, x$n_pairs, length(FEATS), inp$features, N_PAIRS))
  invisible(TRUE)
}
cmp <- function(r, s) {
  m <- merge(r[, .(pair, sr = sign)], s[, .(pair, ss = sign)], by = "pair", all = TRUE)
  both <- !is.na(m$sr) & !is.na(m$ss)
  data.table(n_ref = nrow(r), n_seed = nrow(s), identical = sum(both & m$sr == m$ss), sign_flips = sum(both & m$sr != m$ss),
             added = sum(is.na(m$sr)), dropped = sum(is.na(m$ss)),
             jaccard = if (nrow(m)) sum(both & m$sr == m$ss) / nrow(m) else NA_real_)
}
na_row <- data.table(n_ref = NA_integer_, n_seed = NA_integer_, identical = NA_integer_, sign_flips = NA_integer_, added = NA_integer_,
                     dropped = NA_integer_, jaccard = NA_real_)
ETYPES <- c("all", "TF-enhancer", "enhancer-gene", "other")

rows <- list()
for (sd in seeds) {
  pl <- plan[seed == sd]
  if (pl$refit != "yes") {
    rows[[length(rows) + 1]] <- cbind(data.table(seed = sd, ref_seed = ref_seed, group = NA_character_, sample = NA_character_,
                                                 reference_network = NA_character_, call = NA_character_, edge_set = NA_character_,
                                                 edge_type = NA_character_, status = "prior_identical_no_refit"), na_row,
                                      data.table(note = pl$reason))
    cat(sprintf("REPORT seed %d: %s\n", sd, pl$reason))
    next
  }
  for (k in keys) {
    ks <- strsplit(k, "|", fixed = TRUE)[[1]]; g <- ks[1]; s <- ks[2]; ref <- ks[3]
    for (cl in calls) {
      fs <- need_file(file.path(p$ss_root, sprintf("seed_%d", sd), "05_cleo", "group", g, "real", "called", cl, paste0("single_", s), "called_edges.tsv.gz"))
      fm <- need_file(file.path(p$main_root, "group", g, "real", "called", cl, ref, "called_edges.tsv.gz"))
      base <- data.table(seed = sd, ref_seed = ref_seed, group = g, sample = s, reference_network = ref, call = cl)
      stub <- c(main = cleo_is_stub(fm), seed = cleo_is_stub(fs))
      if (any(stub)) {
        lbl <- paste(sprintf("%s network NOT BUILT (CLEO-W561): %s", names(stub)[stub], vapply(c(fm, fs)[stub], cleo_stub_line, "")), collapse = " | ")
        rows[[length(rows) + 1]] <- cbind(base, data.table(edge_set = "full", edge_type = "all", status = CLEO_STUB_STATUS), na_row,
                                          data.table(note = paste("excluded:", lbl)))
        cat(sprintf("### EXCLUDED seed %d, %s / %s, call %s: %s\n", sd, g, s, cl, lbl))
        next
      }
      same_kind(fm, fs)
      r <- called_set(fm, cl, ref, sprintf("main %s/real %s", g, ref)); q <- called_set(fs, cl, paste0("single_", s), sprintf("seed %d %s/real single_%s", sd, g, s))
      i_full <- length(rows) + 1L                       # the full / all row of this network
      for (es in c("full", "strict")) {
        rr <- if (es == "strict") r[strict == TRUE] else r; qq <- if (es == "strict") q[strict == TRUE] else q
        for (et in ETYPES) {
          a <- if (et == "all") rr else rr[edge_type == et]; b <- if (et == "all") qq else qq[edge_type == et]
          rows[[length(rows) + 1]] <- cbind(base, data.table(edge_set = es, edge_type = et, status = "compared"), cmp(a, b),
                                            data.table(note = if (es == "full") "" else if (cleo_call_mode(cl) == "global_fdr") "strict = strict_called (call B)" else "strict = the strict filter (local_p)"))
        }
      }
      x <- rows[[i_full]]
      cat(sprintf("REPORT seed %d, %s / %s (vs %s), call %s: %d vs %d called edges | identical %d | added %d | dropped %d | sign flips %d | Jaccard %.4f\n",
                  sd, g, s, ref, cl, x$n_ref, x$n_seed, x$identical, x$added, x$dropped, x$sign_flips, x$jaccard))
    }
  }
}
tab <- rbindlist(rows)
cleo_write_table(tab, sm@output[["table"]], "no seed compared", sep = "\t", na = "NA", quote = FALSE)

# ── plain summary ──────────────────────────────────────────────────────────────────────────────────────────────────
pri <- readLines(inp$prior_summary, warn = FALSE, encoding = "UTF-8")
out <- c("CLEO seed sensitivity of the motif cap's random tie step (prior_seed_sensitivity_all)",
         sprintf("Main run seed: %d | extra seeds: %s | calls: %s", ref_seed, paste(seeds, collapse = ", "), paste(calls, collapse = ", ")),
         "", "PRIOR", paste0("  ", pri), "", "NETWORKS (real-arm single-sample networks, refitted only for a seed whose prior among the selected features changed)")
for (sd in seeds) {
  t <- tab[seed == sd]
  if (t$status[1] == "prior_identical_no_refit") { out <- c(out, sprintf("  seed %d: %s", sd, t$note[1])); next }
  for (cl in calls) for (es in c("full", "strict")) {
    u <- t[call == cl & status == "compared" & edge_set == es & edge_type == "all"]
    nb <- t[call == cl & status == CLEO_STUB_STATUS, .N]
    out <- c(out, sprintf("  seed %d, call %s, %s networks: %d networks compared%s | called edges %d (main) vs %d (seed) | identical %d | added %d | dropped %d | sign flips %d | Jaccard median %s (range %s - %s)",
                          sd, cl, es, nrow(u), if (nb) sprintf(" (%d excluded: NOT BUILT, W561)", nb) else "", sum(u$n_ref), sum(u$n_seed), sum(u$identical),
                          sum(u$added), sum(u$dropped), sum(u$sign_flips),
                          if (nrow(u)) format(round(median(u$jaccard, na.rm = TRUE), 4)) else "NA",
                          if (nrow(u)) format(round(min(u$jaccard, na.rm = TRUE), 4)) else "NA", if (nrow(u)) format(round(max(u$jaccard, na.rm = TRUE), 4)) else "NA"))
  }
}
out <- c(out, "", "FILES (results/04_prior/seed_sensitivity/)",
         "  prior_comparison.tsv   per seed x level x source x edge type: n_ref (main), n_seed, identical, added (seed only), dropped (main only),",
         "                         jaccard = identical / union, changed_values (same key, other values: motif_ids / best_score, or a pair's sources),",
         "                         ties_left_to_random / motifs_with_random_ties (that collection's; source all = the total over CORE + UNVALIDATED; NA for a non-motif source).",
         "                         Levels: motif_hits, prior_all_peaks, prior_data, prior_selected_features (MAIN features), selected_features.",
         "  tie_counts.tsv         per seed x JASPAR collection: capped motifs, motifs cut inside a tie, tied peaks and how each step resolved them.",
         "  refit_plan.tsv         per seed: refit yes / no and why.",
         "  network_comparison.tsv per seed x group x sample x call x edge_set (full | strict) x edge_type: n_ref, n_seed, identical (same pair,",
         "                         same sign), sign_flips, added, dropped, jaccard = identical / union of pairs; status compared |",
         "                         not_built_prior_floor (W561 stub, excluded) | prior_identical_no_refit (one row per such seed).")
writeLines(out, sm@output[["summary"]])
cat(paste0(out, "\n"), sep = "")
cleo_log_done(sm)
