# Rule feat_combine_genes: the variable genes of the run, ranked across samples.
# Module 03 port.
#
# Port of Skin UnionHVGs.R:35-92:
#   per sample: percentile = rank(standardised variance) / n kept (0 if not kept)        -> rank_features.R
#   combined = min across samples (or mean); order by combined desc, mean percentile desc
#   pool = top min(n, #genes with combined > 0); force_include genes appended after ranking, STOP if one is not
#   detected in every sample; diagnostics table of every gene
# Changes, all decided: n = features.n_hvg = the FINAL number of genes (default 1000, the Skin reproduction pins
# 1700 = Skin's hvg_pool_n); one force_include list shared with module 05; a run with one sample is allowed with a
# NOTE (Skin stopped); ties after the mean percentile broken by name in C-locale order; all pairwise
# Spearman correlations (Skin printed samples 1 vs 2 only); outputs = the selected rows with their scores + a
# table of every gene.
# Identity TFs (features.identity_tfs; cleo_identity_tfs in features_lib.R): TFs (Lambert + JASPAR
# CORE motif, module 04's criteria) in the top mean_expression_top_fraction of mean expression in EVERY sample and still
# variable in every sample are appended after the force_include genes (flag identity_tf; NOT counted in n_hvg, like
# force_include). Every TF of the data with its scores -> identity_tfs.tsv (header only when the rule is off).

log_path <- snakemake@log[[1]]
dir.create(dirname(log_path), recursive = TRUE, showWarnings = FALSE)
con <- file(log_path, open = "wt")
sink(con, split = TRUE); sink(con, type = "message")
on.exit({ try(sink(type = "message"), silent = TRUE); try(sink(), silent = TRUE); try(close(con), silent = TRUE) }, add = TRUE)

common <- file.path(snakemake@scriptdir, "..", "common")
source(file.path(common, "cleo_errors.R")); source(file.path(common, "cleo_log.R"))
source(file.path(snakemake@scriptdir, "features_lib.R"))
cleo_log_start(snakemake)
set.seed(as.integer(snakemake@params[["seed"]]))

samples <- as.character(unlist(snakemake@params[["samples"]]))
paths <- as.character(unlist(snakemake@input[["ranks"]]))
n_hvg <- as.integer(snakemake@params[["n_hvg"]])
rank_method <- as.character(snakemake@params[["rank_method"]])
force_include <- as.character(unlist(snakemake@params[["force_include"]]))
id_on <- isTRUE(as.logical(snakemake@params[["identity_enabled"]]))
id_frac <- as.numeric(snakemake@params[["identity_fraction"]])
if (length(paths) != length(samples)) cleo_fail("E901", "number of rank tables != number of samples")
if (length(samples) == 1)
  cat("[CLEO] NOTE: one sample in this run: its own percentiles are the combined score (nothing to combine; F-7)\n")

num <- c("n_detected", "pct_detected", "mean", "variance", "variance_expected", "variance_standardized", "percentile")
tables <- setNames(lapply(paths, cleo_read_tsv, numeric_cols = num, logical_cols = c("passed_detection", "selected_in_sample")), samples)
cmb <- cleo_combine(tables, rank_method)
cleo_log_count("genes per sample: in the object / passing detection",
               n = paste(sprintf("%s %d / %d", samples, sapply(tables, nrow), sapply(tables, function(t) sum(t$passed_detection))), collapse = " | "))
cleo_log_count("genes passing detection in EVERY sample / in any sample",
               n = sprintf("%d / %d", cmb$n_detected_all, sum(rowSums(cmb$detected) > 0)))

n_pool <- min(n_hvg, sum(cmb$combined > 0))
if (n_pool == 0) cleo_fail("E401", "no gene has a combined score > 0 (none passes detection in every sample with rank_method min)")
if (n_pool < n_hvg)
  cat(sprintf("[CLEO] NOTE: only %d genes have a combined score > 0, fewer than features.n_hvg = %d; all are kept\n", n_pool, n_hvg))
pool <- cmb$order[seq_len(n_pool)]
cut <- min(cmb$combined[pool])
cleo_log_count(sprintf("variable genes (top features.n_hvg by %s percentile across samples)", rank_method), n = n_pool)
cat(sprintf("REPORT lowest combined percentile kept: %.4f\n", cut))
n_tie <- sum(cmb$combined == cut & cmb$mean_pct == cmb$mean_pct[pool[n_pool]])
if (n_tie > 1) cat(sprintf("REPORT %d genes tie with the last kept gene on both scores; the C-locale name order decides (F-11)\n", n_tie))

forced_added <- character(0)
if (length(force_include)) {
  ok <- force_include %in% cmb$features   # absent from every object = not detected
  ok[ok] <- rowSums(cmb$detected[force_include[ok], , drop = FALSE]) == length(samples)   # Skin UnionHVGs.R:60-61
  if (!all(ok))
    cleo_fail("E403", sprintf("features.force_include: %s not detected (in >= the detection minimum of metacells) in every sample",
                              paste(force_include[!ok], collapse = ", ")))
  cat(sprintf("REPORT force_include genes (per-sample percentile; combined cut-off %.4f):\n", cut))
  for (g in force_include)
    cat(sprintf("REPORT   %s: %s | combined %.3f | already among the variable genes: %s\n", g,
                paste(sprintf("%s %.3f", samples, cmb$pct[g, ]), collapse = ", "), cmb$combined[g], g %in% pool))
  forced_added <- setdiff(force_include, pool)
  cleo_log_count("force_include genes added (not already selected)", n = if (length(forced_added)) paste(forced_added, collapse = ", ") else "0")
}

# ── identity TFs ──
id_cols <- c("feature", "identity_tf", "added", "in_top_every_sample", "variable_every_sample", "n_samples_failing",
             "worst_mean_rank", "worst_mean_rank_fraction", "worst_mean_rank_sample", "min_pct", "min_pct_sample",
             paste0("mean_rank_", samples))
id_added <- character(0)
id_tab <- stats::setNames(data.frame(matrix(nrow = 0, ncol = length(id_cols))), id_cols)
if (id_on) {
  ep <- as.character(unlist(snakemake@input[["expr"]]))
  if (length(ep) != length(samples)) cleo_fail("E414", sprintf("%d gene expression tables for %d samples", length(ep), length(samples)))
  expr <- setNames(lapply(ep, cleo_read_tsv, numeric_cols = c("n_detected", "mean_log1p_cp10k", "var_log1p_cp10k"), logical_cols = "constant"), samples)
  tf_cand <- cleo_read_tsv(snakemake@input[["tf_candidates"]], logical_cols = "has_core_motif")
  if (!all(c("up", "has_core_motif") %in% names(tf_cand)) || !nrow(tf_cand))
    cleo_fail("E414", sprintf("%s: not a TF candidate table (columns up, has_core_motif)", snakemake@input[["tf_candidates"]]))
  it <- cleo_identity_tfs(tables, expr, tf_cand, id_frac)
  for (i in seq_len(nrow(it$per_sample))) with(it$per_sample[i, ], cleo_log_count(
    sprintf("identity TFs: %s: genes ranked by mean expression (passing detection) / in the top %g (rank <= %d) / of them TFs (Lambert + JASPAR CORE)", sample, id_frac, k),
    n = sprintf("%d / %d / %d", n_ranked, n_top, n_top_tf)))
  cleo_log_count("identity TFs: TFs (Lambert + JASPAR CORE) in the data / in the top fraction in every sample / also variable in every sample (= identity TFs)",
                 n = sprintf("%d / %d / %d", nrow(it$cand), sum(it$cand$in_top_every_sample), length(it$identity)))
  if (length(it$warn))
    cleo_warn("W404", sprintf("%d TF(s) only just miss the rule (top %g of mean expression): %s. Every TF of the data with its per-sample ranks: identity_tfs.tsv",
                              length(it$warn), id_frac, paste(it$warn, collapse = "; ")))
  id_added <- intersect(cmb$order, setdiff(it$identity, c(pool, forced_added)))    # in ranking order
  it$cand$added <- it$cand$feature %in% id_added
  for (j in which(it$cand$identity_tf)) with(it$cand[j, ], cat(sprintf(
    "REPORT identity TF %s: worst-sample mean-expression rank %d of %d (%.4f, %s) | lowest variability percentile %.3f (%s) | %s\n",
    feature, as.integer(worst_mean_rank), it$per_sample$n_ranked[it$per_sample$sample == worst_mean_rank_sample], worst_mean_rank_fraction,
    worst_mean_rank_sample, min_pct, min_pct_sample,
    if (feature %in% pool) "already among the top n_hvg genes" else if (feature %in% forced_added) "already added by force_include" else "added")))
  cleo_log_count("identity TFs added (not already selected)", n = if (length(id_added)) paste(id_added, collapse = ", ") else "0")
  id_tab <- it$cand[, id_cols]
} else cat("[CLEO] NOTE: features.identity_tfs.enabled is false: no identity TFs added\n")

selected <- c(pool, forced_added, id_added)
cleo_log_count("variable genes written (incl. force_include and identity TFs)", n = length(selected))

cleo_log_spearman(cleo_pairwise_spearman(tables), "genes")
cleo_log_own_tops(tables, selected, "genes")

pc <- as.data.frame(cmb$pct, check.names = FALSE); names(pc) <- paste0("pct_", samples)
all_tab <- data.frame(feature = cmb$features, n_samples_detected = as.integer(rowSums(cmb$detected)),
                      combined = cmb$combined, mean_pct = cmb$mean_pct, pc, stringsAsFactors = FALSE, check.names = FALSE)
all_tab$selected <- all_tab$feature %in% pool
all_tab$forced <- all_tab$feature %in% forced_added
all_tab$identity_tf <- all_tab$feature %in% id_added
all_tab$selected_final <- all_tab$feature %in% selected
all_tab <- all_tab[match(cmb$order, all_tab$feature), ]
all_tab$rank <- seq_len(nrow(all_tab))
sel_tab <- all_tab[match(selected, all_tab$feature), c("feature", "rank", "combined", "mean_pct", names(pc), "forced", "identity_tf")]

cleo_write_tsv(sel_tab, snakemake@output[["genes"]])
cleo_write_tsv(all_tab[, c("feature", "rank", "n_samples_detected", "combined", "mean_pct", names(pc), "selected", "forced", "identity_tf", "selected_final")],
               snakemake@output[["ranking"]])
cleo_write_tsv(id_tab, snakemake@output[["identity"]])
cleo_ranking_plot(all_tab, cut, snakemake@output[["plot"]], "genes", samples, selected)
cleo_log_done(snakemake)
