# cleo_build_sample_network — the SINGLE-SAMPLE network of one sample (the "single" fit arm of the 2 x 2 design):
# ridge only, no fusion, fitted on ALL the sample's metacells at its own CV lambda
# (lambda_min of cleo_tune_ridge) with the GROUP's target (prior_strength.yaml: the group's a, or a = 0 / DAIE for a
# no-prior arm), then the same empirical-null local FDR and the same cleo.network.p_cuts as the fused networks, so the
# cells of the 2 x 2 table are comparable. Safety is re-checked at every cut: the group's a is chosen safe by the
# calibration's rule (calibrate_prior.R:48), but on the FULL data a sample can still fail the prior floor (the E510
# condition). that no longer stops the run; the network is written as a labelled STUB
# (CLEO-W561: every output exists, 0 edge rows, first line "# CLEO WARNING W561: NETWORK NOT BUILT - prior floor (E510):
# ..."), passed through by the calling step and excluded + labelled by every downstream reader.
# This is exactly the separate fit that cleo_replicate_edges used to make internally (replicate_edges.R @ 0230c65,
# lines 20-30); replicate_edges now reads these files (regression: keratinocyte 575 / 446 edges, 104 replicated).
# Written for EVERY sample, also for 1-sample groups (then identical to the group's ridge-only network; NOTE), so module
# 11 and the reports find one path per sample: results/05_cleo/group/{group}/{prior}/sample_network/{sample}/.
# Outputs: edges.tsv.gz (every pair: node types, prior flag, pcor, p_nonnull, in_network at the highest cut),
# network_summary.tsv (per cut: edges, prior edges, weakest kept |pcor|, prior enrichment; n metacells, n features,
# lambda, eta0), network.graphml (edges at the highest cut).
source(file.path(snakemake@scriptdir, "cleo_common.R"))
sm <- snakemake; cleo_open_log(sm)
cuts <- sort(as.numeric(unlist(sm@params$p_cuts))); top <- max(cuts)
smp <- sm@wildcards$sample; grp_samples <- unlist(sm@params$group_samples)
ftab <- fread(sm@input$features, sep = "\t", na.strings = c("", "NA")); ftype <- setNames(ftab$type, ftab$feature)
Y <- read_feature_matrix(sm@input$matrix, features = ftab$feature, label = smp); feats <- colnames(Y)   # by NAME
st <- read_strength(sm@input$strength)
lt <- fread(sm@input$ridge, sep = "\t")
if (!identical(as.character(lt$sample[1]), smp)) cleo_fail("E502", sprintf("%s: the ridge file is for sample %s", smp, lt$sample[1]))
lam <- lt$lambda_min[1]
A <- read_prior_adjacency(sm@input$prior, feats)
S <- covML(Y); Q <- target_for(st, A, S = S)
P <- fit_ridge(S, lam, Q)
if (is.null(P)) cleo_fail("E502", sprintf("%s: single-sample ridge fit failed at lambda %g", smp, lam))
pc <- to_pcor(P); ut <- upper.tri(pc); idx <- which(ut, arr.ind = TRUE)
w <- pc[ut]
# ---- perm_noprior: no fdrtool here and no "not built" gate --------------------------------
# The network is always built; the only prior protection is the calling step's floor on prior pairs (call_perm.R), and
# its per-pair evidence is the permutation q-value (q_perm, pairs_q.tsv.gz). So no P(non-null) column, no per-cut rows.
if (identical(sm@params$calling_mode, "perm_noprior")) {
  A0 <- read_prior_adjacency(sm@input$prior, feats)
  bi0 <- builtin_prior_pcor(if (st$target_type == "daie") diag(length(feats)) else Q, A0)
  cat(sprintf("Sample %s (group %s) | %d metacells x %d features | lambda_min %.6g | target %s a = %g | perm_noprior: no fdrtool, no prior-floor gate (the call floors prior pairs)\n",
              smp, sm@wildcards$group, nrow(Y), ncol(Y), lam, st$target_type, as.numeric(st$a)))
  edges <- data.table(node_1 = feats[idx[, 1]], node_2 = feats[idx[, 2]], type_1 = unname(ftype[feats[idx[, 1]]]),
                      type_2 = unname(ftype[feats[idx[, 2]]]), prior = A0[ut] > 0, pcor = w)
  fwrite(edges, sm@output$edges, sep = "\t")
  fwrite(data.table(network = smp, calling_mode = "perm_noprior", mode = "single_sample", n_pairs = nrow(edges),
                    n_prior_pairs = sum(edges$prior), n_metacells = nrow(Y), n_features = ncol(Y), lambda = lam,
                    target_type = st$target_type, a = as.numeric(st$a), group_size = length(grp_samples), builtin_prior_pcor = bi0),
         sm@output$summary, sep = "\t")
  g <- igraph::make_empty_graph(n = 0, directed = FALSE) + igraph::vertices(feats, type = unname(ftype[feats]))
  igraph::write_graph(g, sm@output$graph, format = "graphml")     # nodes only: the called network is under called/<call>/
  cleo_log_count("single-sample network pairs (perm_noprior: called by cleo_call_network)", n = nrow(edges))
  cleo_log_done(sm)
  quit(save = "no", status = 0)
}
ln <- p_nonnull(w)
cat(sprintf("Sample %s (group %s, %d sample(s)) | %d metacells x %d features (n / p = %.2f) | lambda_min %.6g | target %s a = %g | eta0 %.3f\n",
            smp, sm@wildcards$group, length(grp_samples), nrow(Y), ncol(Y), nrow(Y) / ncol(Y), lam, st$target_type,
            as.numeric(st$a), ln$eta0))
if (length(grp_samples) == 1)
  cat("NOTE   1-sample group: this network is the same fit as the group's ridge-only network (cleo_build_network).\n")

prior <- A[ut] > 0
bi <- builtin_prior_pcor(if (st$target_type == "daie") diag(length(feats)) else Q, A)   # daie: diagonal target, 0
unsafe <- list()          # cuts where the prior floor fails (CLEO-E510 condition): -> a labelled STUB (W561)
summ <- rbindlist(lapply(cuts, function(cc) {
  keep <- ln$p > cc; mk <- if (any(keep)) min(abs(w[keep])) else NA_real_
  ok <- is.na(mk) || bi < mk
  cat(sprintf("SAFETY [%s, P > %s]: built-in prior pcor %.4f vs weakest kept |pcor| %s -> %s\n", smp, cc, bi,
              if (is.na(mk)) "NA (no edges)" else sprintf("%.4f", mk), if (ok) "OK" else "UNSAFE"))
  if (!ok) unsafe[[length(unsafe) + 1]] <<- data.table(cut = cc, builtin_prior_pcor = bi, weakest_kept_abs_pcor = mk, edges_at_cut = sum(keep))
  data.table(network = smp, cut = cc, mode = "single_sample", edges = sum(keep), prior_edges = sum(keep & prior),
             min_abs_pcor = mk, prior_enrichment = mean(keep[prior]) / mean(keep[!prior]),
             n_metacells = nrow(Y), n_features = ncol(Y), lambda = lam, target_type = st$target_type,
             a = as.numeric(st$a), eta0 = ln$eta0, group_size = length(grp_samples))
}))
print(summ[, .(network, cut, edges, prior_edges, min_abs_pcor, prior_enrichment)], digits = 4)
edges <- data.table(node_1 = feats[idx[, 1]], node_2 = feats[idx[, 2]],
                    type_1 = unname(ftype[feats[idx[, 1]]]), type_2 = unname(ftype[feats[idx[, 2]]]),
                    prior = prior, pcor = w, p_nonnull = ln$p, in_network = ln$p > top)

if (length(unsafe)) {
  # ---- PRIOR FLOOR FAILED (was a hard stop, CLEO-E510): a labelled STUB, NOT an empty network (b) ----
  # Every output exists; edges.tsv.gz has 0 rows; every table starts with the W561 line (common/cleo_tables.R). The
  # calling step and every downstream reader detect it, exclude this network and label it (not_built_prior_floor);
  # WARNINGS_prior_floor.tsv lists it (cleo_prior_floor_warnings).
  us <- rbindlist(unsafe)
  vs <- sm@wildcards[["vset"]]
  where <- sprintf("%s, prior arm %s (group %s%s)", smp, sm@wildcards$prior, sm@wildcards$group,
                   if (is.null(vs)) "" else sprintf(", variant set %s", vs))
  nums <- paste(sprintf("P > %s: built-in prior pcor %.4f >= weakest kept |pcor| %.4f (%d edges at this cut)", us$cut,
                        us$builtin_prior_pcor, us$weakest_kept_abs_pcor, us$edges_at_cut), collapse = "; ")
  stub_line <- sprintf('%s - prior floor (E510): %s: %s. This is NOT "0 edges called".', CLEO_STUB_MARK, where, nums)
  bar <- strrep("#", 118)
  cat(paste0("\n", bar, "\n",
             "###  CLEO WARNING W561: NETWORK NOT BUILT - prior floor (CLEO-E510 condition)\n",
             sprintf("###  sample %s | prior arm %s | group %s%s\n", smp, sm@wildcards$prior, sm@wildcards$group, if (is.null(vs)) "" else paste(" | variant set", vs)),
             paste(sprintf("###  P > %s: built-in prior pcor %.4f >= weakest kept |pcor| %.4f (%d edges at this cut)\n", us$cut,
                           us$builtin_prior_pcor, us$weakest_kept_abs_pcor, us$edges_at_cut), collapse = ""),
             "###  The prior ALONE could pass an edge of this single-sample network, so the network is NOT BUILT.\n",
             "###  Every output of this rule is a labelled STUB: 0 edge rows, first line '# CLEO WARNING W561: NETWORK NOT BUILT ...'.\n",
             "###  Downstream steps EXCLUDE this network and LABEL it (status not_built_prior_floor).\n",
             "###  This is NOT \"0 edges called\". The run-level list: results/05_cleo/global/WARNINGS_prior_floor.tsv\n",
             bar, "\n\n"))
  cleo_warn("W561", sprintf("%s: %s", where, nums))
  cleo_write_stub(edges[0], sm@output$edges, stub_line)
  ssum <- merge(summ, us[, .(cut, builtin_prior_pcor, prior_floor_ok = FALSE)], by = "cut", all.x = TRUE, sort = FALSE)
  ssum[is.na(prior_floor_ok), `:=`(builtin_prior_pcor = bi, prior_floor_ok = TRUE)]
  ssum[, status := CLEO_STUB_STATUS]
  setcolorder(ssum, c(names(summ), "status", "builtin_prior_pcor", "prior_floor_ok"))
  cleo_write_stub(ssum, sm@output$summary, stub_line)
  g <- igraph::make_empty_graph(n = 0, directed = FALSE) + igraph::vertices(feats, type = unname(ftype[feats]))
  igraph::write_graph(g, sm@output$graph, format = "graphml")
  gl <- readLines(sm@output$graph)
  writeLines(c(gl[1], sprintf("<!-- %s -->", gsub("--", "- -", sub("^# ", "", stub_line), fixed = TRUE)), gl[-1]), sm@output$graph)
  cleo_log_count("single-sample network NOT BUILT (W561 stub, prior floor)", n = 0)
  cleo_log_done(sm)
  quit(save = "no", status = 0)
}
fwrite(edges, sm@output$edges, sep = "\t")        # upper-triangle order of the feature list (= selection order)
fwrite(summ, sm@output$summary, sep = "\t")
ke <- edges[in_network == TRUE]
g <- igraph::graph_from_data_frame(ke[, .(node_1, node_2, pcor, p_nonnull, prior)], directed = FALSE,
                                   vertices = data.frame(name = feats, type = unname(ftype[feats])))
igraph::write_graph(g, sm@output$graph, format = "graphml")
cleo_log_count(sprintf("single-sample network edges at P > %s", top), n = nrow(ke))
cleo_log_done(sm)
