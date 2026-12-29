# Module 03 (features): the functions shared by rank_features.R, combine_genes.R and combine_peaks.R.
# Port of the Skin rewrite (Skin = reference):
#   SKIN scripts/metacelling/mcRNA/HVGs/calcHVGs.R:43-51, mcATAC/HVPs/calcHVPs.R:45-55 (detection filter, then VST)
#   SKIN scripts/metacelling/highly_variable/genes/UnionHVGs.R:35-70, peaks/UnionHVPs.R:35-54 (min-rank across samples)
#   SKIN scripts/prior_construction/nested_dict/FilterPeakCatalogue.R:42-53 + rules/prior_construction/nested_dict.smk:16-19
#   (keep peaks overlapping >= 1 cCRE whose class contains "ELS", bedtools half-open overlap)

# ── numbers written to TSV with 17 significant digits (fwrite/write.table keep 15, which can merge two different
#    values into a tie). R reads such a number back to within 1-2 units in the last place (its text-to-number
#    parser is not always exactly rounded; measured: <= 8.9e-16), which cannot reorder percentiles (k / n values differ
#    by far more). Logical -> TRUE/FALSE, NA -> "NA".
cleo_fmt_col <- function(x) {
  if (is.double(x)) ifelse(is.na(x), "NA", sprintf("%.17g", x)) else ifelse(is.na(x), "NA", as.character(x))
}
cleo_write_tsv <- function(df, path) {
  out <- as.data.frame(lapply(df, cleo_fmt_col), stringsAsFactors = FALSE, check.names = FALSE)
  con <- if (grepl("\\.gz$", path)) gzfile(path, "w") else file(path, "w")
  on.exit(close(con))
  utils::write.table(out, con, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
}
# Read a TSV with every value as text first, so a gene called "NA" or a peak name never changes.
cleo_read_tsv <- function(path, numeric_cols = character(0), logical_cols = character(0)) {
  d <- utils::read.delim(path, colClasses = "character", na.strings = character(0), check.names = FALSE,
                         quote = "", comment.char = "")
  for (k in intersect(numeric_cols, names(d))) d[[k]] <- suppressWarnings(as.numeric(d[[k]]))
  for (k in intersect(logical_cols, names(d))) d[[k]] <- d[[k]] == "TRUE"
  d
}

# ── Detection filter as a whole number of metacells.
# Skin kept a feature when  n_detected / n_metacells >= 0.10  (double arithmetic, calcHVGs.R:45-46). Many Skin
# features sit EXACTLY on the boundary (15 of 150 metacells: 120 / 769 / 126 / 373 per sample and modality), so the
# rule must give exactly Skin's answer there. A fraction computed in another precision (e.g. float32) or a naive
# ceiling(fraction * n) can be off by one: ceiling(0.10 * n) happens to be right for 0.10, but e.g. 0.07 * 100 =
# 7.0000000000000009 in floating point, so ceiling() gives 8 where Skin's rule (7 / 100 >= 0.07) keeps 7.
# Here the smallest whole k with k / n >= fraction (Skin's own double comparison) is found once, and features are kept
# when n_detected >= k (an integer comparison).
cleo_min_detected_count <- function(fraction, n) {
  n <- as.integer(n)
  if (fraction <= 0) return(0L)
  k <- max(0L, as.integer(floor(fraction * n)) - 1L)
  while (k < n && k / n < fraction) k <- k + 1L
  k
}

# ── Per-sample ranking of one modality (rules feat_rank_genes / feat_rank_peaks).
# counts: dgCMatrix features x metacells (raw counts). Order: detection filter FIRST, then Seurat VST on the
# kept features' COUNTS (the loess fit is across the features passed in; filter-then-VST reproduces Skin to ~3e-13,
# VST-then-filter does not). percentile = rank(standardised variance, ties "average") / n_kept, the Skin
# formula (UnionHVGs.R:38), computed here so the per-sample table explains itself; 0 for features not kept.
# selected_in_sample (diagnostic only): genes = top n_top by standardised variance; peaks = top
# ceiling(n_kept * top_percent / 100) (Skin calcHVPs.R:52). Ties there broken by feature name (C locale).
cleo_rank_features <- function(counts, min_fraction, n_top = NULL, top_percent = NULL) {
  n_mc <- ncol(counts)
  k_min <- cleo_min_detected_count(min_fraction, n_mc)
  n_det <- as.integer(Matrix::rowSums(counts > 0))
  keep <- n_det >= k_min
  res <- data.frame(feature = rownames(counts), n_detected = n_det, pct_detected = n_det / n_mc,
                    passed_detection = keep, mean = NA_real_, variance = NA_real_, variance_expected = NA_real_,
                    variance_standardized = NA_real_, percentile = 0, selected_in_sample = FALSE,
                    stringsAsFactors = FALSE, check.names = FALSE)
  n_kept <- sum(keep)
  if (n_kept > 0) {
    sub <- counts[keep, , drop = FALSE]
    hvf <- Seurat::FindVariableFeatures(sub, selection.method = "vst", verbose = FALSE)
    if (!identical(rownames(hvf), rownames(sub)))   # names must come back unchanged
      cleo_fail("E901", "Seurat FindVariableFeatures changed the feature names or their order")
    res$mean[keep] <- hvf[["vst.mean"]]
    res$variance[keep] <- hvf[["vst.variance"]]
    res$variance_expected[keep] <- hvf[["vst.variance.expected"]]
    res$variance_standardized[keep] <- hvf[["vst.variance.standardized"]]
    if (anyNA(res$variance_standardized[keep])) cleo_fail("E901", "Seurat VST returned NA standardised variances")
    res$percentile[keep] <- rank(res$variance_standardized[keep], ties.method = "average") / n_kept
    n_sel <- if (!is.null(n_top)) min(as.integer(n_top), n_kept) else ceiling(n_kept * top_percent / 100)
    kf <- which(keep)
    o <- kf[order(-res$variance_standardized[kf], cleo_c_rank(res$feature[kf]))]
    res$selected_in_sample[o[seq_len(n_sel)]] <- TRUE
  }
  res <- res[order(cleo_c_rank(res$feature)), , drop = FALSE]
  rownames(res) <- NULL
  list(table = res, k_min = k_min, n_metacells = n_mc, n_kept = n_kept)
}

# Position of each name in byte (C-locale) order: R's sort()/order() on text follow the session locale.
cleo_c_rank <- function(x) match(x, sort(unique(x), method = "radix"))

# ── Cross-sample combination (rules feat_combine_genes / feat_combine_peaks).
# tables: named list (sample -> per-sample table from cleo_rank_features, read back from TSV).
# pct[feature, sample] = that sample's percentile, 0 where the feature did not pass detection or is absent from the
# sample's object (Skin UnionHV*.R:37-42). combined = min (or mean) across samples (rank_method, Skin :48);
# mean_pct = row mean (Skin's tie-break, :49). Order: combined desc, mean_pct desc, then name in C-locale order (
# Skin used the locale-dependent sort(), checked identical sets on the Skin data).
cleo_combine <- function(tables, rank_method) {
  samples <- names(tables)
  all_f <- sort(unique(unlist(lapply(tables, `[[`, "feature"))), method = "radix")
  pct <- matrix(0, nrow = length(all_f), ncol = length(samples), dimnames = list(all_f, samples))
  det <- matrix(FALSE, nrow = length(all_f), ncol = length(samples), dimnames = list(all_f, samples))
  for (s in samples) {
    t <- tables[[s]]
    pct[t$feature, s] <- ifelse(t$passed_detection, t$percentile, 0)
    det[t$feature, s] <- t$passed_detection
  }
  combined <- if (rank_method == "min") apply(pct, 1, min) else rowMeans(pct)
  mean_pct <- rowMeans(pct)
  ord <- order(-combined, -mean_pct, seq_along(all_f))   # all_f is already in C-locale order
  list(features = all_f, pct = pct, detected = det, combined = combined, mean_pct = mean_pct, order = all_f[ord],
       n_detected_all = sum(rowSums(det) == length(samples)))
}

# ── Identity TFs (features.identity_tfs; rules feat_gene_expression + feat_combine_genes).
# A gene is an identity TF when ALL of:
#   (1) TF: a Lambert 2018 TF with >= 1 JASPAR CORE motif (tf_cand = cleo_tf_candidates(), module 04's criteria);
#   (2) in the top `fraction` of MEAN expression in EVERY sample: per sample, the genes passing detection
#       (passed_detection = the min_detected_fraction rule) are ranked by mean log1p CP10k over the sample's metacells
#       (rank 1 = highest; ties share the best rank, "min"); top = rank <= k, k = the smallest whole number with
#       k / n >= fraction (cleo_min_detected_count: the same whole-number rule as detection, no 0.1 * n rounding);
#   (3) still in module 03's ranking with variability in every sample (no dummy columns, E501): passes detection,
#       percentile > 0, Seurat VST variance > 0 and log1p CP10k not constant over the metacells, in EVERY sample.
# tables = per-sample rank tables (cleo_rank_features), expr = per-sample expression tables (gene_expression.R),
# both named by sample. Returns list(cand = one row per TF of the data, identity = names passing, per_sample = counts,
# warn = W404 texts). Matching TF names is upper-case (as module 04); spelling is kept from the data.
cleo_identity_tfs <- function(tables, expr, tf_cand, fraction) {
  samples <- names(tables)
  if (!identical(sort(names(expr)), sort(samples))) cleo_fail("E414", "the expression tables are not those of the run's samples")
  all_f <- sort(unique(unlist(lapply(tables, `[[`, "feature"))), method = "radix")
  ns <- length(samples)
  rk <- matrix(NA_real_, length(all_f), ns, dimnames = list(all_f, samples))   # mean-expression rank (NA = not ranked)
  top <- ok3 <- matrix(FALSE, length(all_f), ns, dimnames = list(all_f, samples))
  pct <- matrix(0, length(all_f), ns, dimnames = list(all_f, samples))
  per <- data.frame(sample = samples, n_ranked = 0L, k = 0L, n_top = 0L, n_top_tf = 0L, stringsAsFactors = FALSE)
  tf_up <- toupper(tf_cand$up[tf_cand$has_core_motif])
  for (i in seq_along(samples)) {
    s <- samples[i]; t <- tables[[s]]; e <- expr[[s]]
    if (!setequal(t$feature, e$feature) || anyDuplicated(e$feature))
      cleo_fail("E414", sprintf("%s: the gene expression table and the gene rank table list different genes (both must come from the same metacell object)", s))
    e <- e[match(t$feature, e$feature), ]
    u <- t$passed_detection
    k <- cleo_min_detected_count(fraction, sum(u))
    r <- rep(NA_real_, nrow(t))
    r[u] <- rank(-e$mean_log1p_cp10k[u], ties.method = "min")
    rk[t$feature, s] <- r
    tp <- !is.na(r) & r <= k
    top[t$feature, s] <- tp
    pct[t$feature, s] <- ifelse(u, t$percentile, 0)
    ok3[t$feature, s] <- u & t$percentile > 0 & !is.na(t$variance) & t$variance > 0 & !e$constant
    per[i, c("n_ranked", "k", "n_top", "n_top_tf")] <- c(sum(u), k, sum(tp), sum(tp & toupper(t$feature) %in% tf_up))
  }
  g <- all_f[toupper(all_f) %in% tf_up]
  n_rk <- setNames(per$n_ranked, samples)
  frac <- sweep(rk[g, , drop = FALSE], 2, n_rk, "/")
  fails <- !(top[g, , drop = FALSE] & ok3[g, , drop = FALSE])
  worst_s <- apply(ifelse(is.na(frac), Inf, frac), 1, which.max)
  low_s <- apply(pct[g, , drop = FALSE], 1, which.min)
  cand <- data.frame(feature = g, in_top_every_sample = rowSums(top[g, , drop = FALSE]) == ns,
                     variable_every_sample = rowSums(ok3[g, , drop = FALSE]) == ns, n_samples_failing = as.integer(rowSums(fails)),
                     worst_mean_rank = rk[g, , drop = FALSE][cbind(seq_along(g), worst_s)],
                     worst_mean_rank_fraction = frac[cbind(seq_along(g), worst_s)],
                     worst_mean_rank_sample = samples[worst_s],
                     min_pct = pct[g, , drop = FALSE][cbind(seq_along(g), low_s)], min_pct_sample = samples[low_s],
                     stringsAsFactors = FALSE, check.names = FALSE)
  if (!length(g)) cand$worst_mean_rank_sample <- cand$min_pct_sample <- character(0)
  cand$identity_tf <- cand$in_top_every_sample & cand$variable_every_sample
  mr <- as.data.frame(rk[g, , drop = FALSE], check.names = FALSE); names(mr) <- paste0("mean_rank_", samples)
  cand <- cbind(cand, mr)
  cand <- cand[order(!cand$identity_tf, cand$n_samples_failing, cand$worst_mean_rank_fraction, cleo_c_rank(cand$feature)), ]
  rownames(cand) <- NULL
  # near misses (W404, one warning for all; every TF with its ranks is in identity_tfs.tsv): (a) top in every sample
  # but not variable in some sample; (b) passes in every sample but one (with 2 samples: in one of the two)
  warn <- character(0)
  for (j in which(!cand$identity_tf)) {
    x <- cand[j, ]
    bad <- samples[fails[x$feature, ]]
    if (x$in_top_every_sample && !x$variable_every_sample)
      warn <- c(warn, sprintf("%s (top in every sample; not variable in %s)", x$feature, paste(bad, collapse = ", ")))
    else if (x$n_samples_failing == 1)
      warn <- c(warn, sprintf("%s (all samples but %s: %s)", x$feature, bad,
                              if (is.na(rk[x$feature, bad])) "does not pass detection there"
                              else if (!top[x$feature, bad]) sprintf("mean-expression rank %d of %d, top = rank <= %d", as.integer(rk[x$feature, bad]),
                                                                     n_rk[[bad]], per$k[per$sample == bad])
                              else "not variable there"))
  }
  list(cand = cand, identity = cand$feature[cand$identity_tf], per_sample = per, warn = warn)
}

# Spearman correlation of the standardised variance between every pair of samples on their shared kept features
# (Skin printed samples 1 vs 2 only, UnionHVGs.R:76-77; all pairs).
cleo_pairwise_spearman <- function(tables) {
  s <- names(tables)
  if (length(s) < 2) return(numeric(0))
  out <- c()
  for (a in seq_along(s)) for (b in seq_along(s)) if (a < b) {
    ta <- tables[[a]][tables[[a]]$passed_detection, ]; tb <- tables[[b]][tables[[b]]$passed_detection, ]
    sh <- intersect(ta$feature, tb$feature)
    if (length(sh) > 2)
      out[paste(s[a], s[b], sep = " vs ")] <- stats::cor(ta$variance_standardized[match(sh, ta$feature)],
                                                         tb$variance_standardized[match(sh, tb$feature)],
                                                         method = "spearman")
  }
  out
}

cleo_log_spearman <- function(rho, what) {
  if (!length(rho)) { cat(sprintf("NOTE   %s: one sample, no cross-sample correlation\n", what)); return(invisible()) }
  cat(sprintf("REPORT %s: Spearman rho of standardised variance between samples (shared features), %d pair(s): median %.3f | min %.3f (%s) | max %.3f (%s)\n",
              what, length(rho), stats::median(rho), min(rho), names(rho)[which.min(rho)], max(rho), names(rho)[which.max(rho)]))
}

# Per-sample own top lists (diagnostic, Skin UnionHV*.R:57-67): size, how many of the selected features they contain.
cleo_log_own_tops <- function(tables, selected, what) {
  for (s in names(tables)) {
    own <- tables[[s]]$feature[tables[[s]]$selected_in_sample]
    cat(sprintf("REPORT %s: %s own top list %d | selected features also in it: %d of %d\n", what, s, length(own),
                sum(selected %in% own), length(selected)))
  }
  if (length(tables) >= 2) {
    own <- lapply(tables, function(t) t$feature[t$selected_in_sample])
    cat(sprintf("REPORT %s: features in EVERY sample's own top list: %d\n", what, length(Reduce(intersect, own))))
  }
}

# ── ENCODE cCREs (GenomicRanges with BED semantics, one helper so 03 and 04 share the rule).
# File: 6 tab-separated columns, no header: chr, start (0-based), end, DHS id (EH38D...), cCRE id (EH38E...), class
# (V3-style names such as "dELS", "pELS,CTCF-bound", "PLS"). Fails CLEO-E405 if missing, damaged, not the expected
# file (md5) or malformed.
# md5_unzipped = the md5 of the UNCOMPRESSED content recorded in resources/manifest.yaml (rule param).
# The content md5 is checked, not the md5 of the .gz bytes, so a copy re-compressed with other gzip
# settings is still accepted while any change to the cCREs themselves is not.
cleo_read_ccres <- function(path, md5_unzipped) {
  # resources_download is still a STUB (rules/common/resources.smk): it would leave an EMPTY file in the cache.
  if (!file.exists(path) || file.info(path)$size == 0)
    cleo_fail("E405", sprintf("%s is missing or empty. The automatic download is not ported yet: copy GRCh38-cCREs.bed.gz (md5 in resources/manifest.yaml) into resources.cache_dir", path))
  if (missing(md5_unzipped) || length(md5_unzipped) != 1 || is.na(md5_unzipped) || !grepl("^[0-9a-f]{32}$", md5_unzipped))
    cleo_fail("E405", sprintf("no valid md5 for %s was passed (got %s); resources/manifest.yaml must record md5_unzipped for encode_ccres_grch38",
                              path, if (missing(md5_unzipped)) "nothing" else paste(md5_unzipped, collapse = ",")))
  cat(sprintf("INFO   cCRE file %s: md5 %s (of the file as stored)\n", path, unname(tools::md5sum(path))))
  # Decompress the whole file once into a temporary plain file (base R gzfile(): data.table::fread() would need the
  # R.utils package for .gz files, which is not in envs/seurat.yaml; found by the pinned-env Skin run).
  # gzfile() also reads a plain (not compressed) file unchanged. ANY warning or error while reading (e.g. "invalid or
  # incomplete compressed data" for a damaged file) stops the run. A file CUT OFF at the end (an interrupted copy)
  # gives NO warning in R (the first 2 MB of the real file decompress silently to 8.4 MB), so the md5
  # check of the decompressed content below is what catches it.
  plain <- tempfile(fileext = ".bed")
  on.exit(unlink(plain), add = TRUE)
  inn <- NULL; out <- NULL
  problem <- tryCatch({
    inn <- gzfile(path, "rb"); out <- file(plain, "wb")
    repeat { b <- readBin(inn, "raw", 1e7); if (!length(b)) break; writeBin(b, out) }
    NULL
  }, warning = function(w) w, error = function(e) e)   # the first warning OR error ends the read
  for (k in list(inn, out)) if (!is.null(k)) try(close(k), silent = TRUE)
  if (!is.null(problem))
    cleo_fail("E405", sprintf(
      "%s could not be read completely (%s): the file is cut off or damaged. Copy it again (sftp) into resources.cache_dir and check it with: gzip -dc <file> | md5sum  (must print %s, resources/manifest.yaml md5_unzipped)",
      path, conditionMessage(problem), md5_unzipped))
  md5 <- unname(tools::md5sum(plain))
  cat(sprintf("INFO   cCRE file %s: md5 %s (of the uncompressed content; expected %s from resources/manifest.yaml)\n", path, md5, md5_unzipped))
  if (!identical(md5, md5_unzipped))
    cleo_fail("E405", sprintf(
      "%s is not the expected cCRE file: md5 of its uncompressed content is %s, resources/manifest.yaml records %s. The file is cut off, damaged or a different version. Copy GRCh38-cCREs.bed.gz again (sftp) into resources.cache_dir and check it with: gzip -dc <file> | md5sum",
      path, md5, md5_unzipped))
  cc <- data.table::fread(file = plain, header = FALSE, sep = "\t", colClasses = list(character = c(1, 4, 5, 6)),
                          showProgress = FALSE)
  if (ncol(cc) < 6) cleo_fail("E405", sprintf("%s: %d columns, expected 6 (chr start end dhs_id ccre_id class)", path, ncol(cc)))
  cc <- cc[, 1:6]
  data.table::setnames(cc, c("chr", "start0", "end", "dhs_id", "ccre_id", "ccre_type"))
  if (!is.numeric(cc$start0) || !is.numeric(cc$end) || anyNA(cc$start0) || anyNA(cc$end) || any(cc$end <= cc$start0))
    cleo_fail("E405", sprintf("%s: start/end columns are not valid BED coordinates", path))
  if (!any(grepl("ELS", cc$ccre_type, fixed = TRUE)))
    cleo_fail("E405", sprintf("%s: no cCRE class contains 'ELS' (classes found: %s)", path,
                              paste(utils::head(unique(cc$ccre_type), 8), collapse = "; ")))
  cc
}

# Overlap (>= 1 shared base, BED half-open: [start0, end) -> 1-based [start0 + 1, end]) of peaks with cCREs.
# Returns, per peak, the overlapping cCREs of ANY class and the ELS flags. has_ELS = any overlapping class contains
# "ELS" (Skin grepl("ELS"), FilterPeakCatalogue.R:50: pELS and dELS, with or without ",CTCF-bound").
cleo_ccre_overlap <- function(peaks, cc) {
  pg <- GenomicRanges::GRanges(peaks$chr, IRanges::IRanges(peaks$start0 + 1, peaks$end))
  cg <- GenomicRanges::GRanges(cc$chr, IRanges::IRanges(cc$start0 + 1, cc$end))
  suppressWarnings(h <- GenomicRanges::findOverlaps(pg, cg))   # warnings = chromosomes present in only one set
  q <- S4Vectors::queryHits(h); s <- S4Vectors::subjectHits(h)
  ty <- cc$ccre_type[s]
  n <- nrow(peaks)
  agg <- function(v) { r <- rep("", n); if (length(q)) { a <- tapply(v, q, function(z) paste(unique(z), collapse = ";")); r[as.integer(names(a))] <- a }; r }
  flag <- function(pattern) { r <- rep(FALSE, n); r[unique(q[grepl(pattern, ty)])] <- TRUE; r }
  data.frame(n_ccres = tabulate(q, nbins = n), ccre_ids = agg(cc$ccre_id[s]), ccre_types = agg(ty),
             has_ELS = flag("ELS"), has_dELS = flag("dELS"), has_pELS = flag("pELS"), has_PLS = flag("PLS"),
             stringsAsFactors = FALSE)
}

# ── One PNG per combine step: left, the combined score of every feature detected in all samples with the cut;
#    right, each sample's own percentile of the selected features (shows whether one sample holds the list back).
cleo_ranking_plot <- function(all_tab, cut, path, what, samples, selected) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  grDevices::png(path, width = 1600, height = 700, res = 120)
  on.exit(grDevices::dev.off())
  graphics::par(mfrow = c(1, 2), mar = c(5, 5, 3, 1))
  sc <- all_tab$combined[all_tab$n_samples_detected == length(samples)]
  graphics::hist(sc, breaks = 50, col = "grey80", border = "white", main = sprintf("%s detected in every sample (n = %d)", what, length(sc)),
                 xlab = "combined percentile across samples", ylab = "number of features")
  graphics::abline(v = cut, col = "firebrick", lwd = 2)
  graphics::mtext(sprintf("cut %.3f: %d selected", cut, length(selected)), side = 3, line = 0.2, col = "firebrick", cex = 0.9)
  sel <- all_tab[match(selected, all_tab$feature), paste0("pct_", samples), drop = FALSE]
  graphics::boxplot(sel, names = samples, las = 2, ylim = c(0, 1), col = "grey90", ylab = "percentile within the sample",
                    main = sprintf("selected %s: percentile in each sample", what), cex.axis = 0.8)
}
