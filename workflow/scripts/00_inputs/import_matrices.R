# entry_point matrices: check and import the inputs of a run that starts at module 05 (the Cleo fit).
# The user gives (config inputs.matrices):
#   features      the feature table (selected_features.tsv format: columns feature, type; type TF / HVG / Enhancer;
#                 one row per feature, in matrix column order)
#   prior_edges   the prior edge list (prior_edges.tsv format: node_1, node_2 [, sources, n_sources]); null = no real-prior arm
#   dir           one matrix per sample: <dir>/<Sample_ID>.feature_matrix.parquet, metacells x features, first column
#                 "metacell", then one numeric column per feature
#   values        zscored = the matrices are already centred and scaled within each sample (a Cleo run's own
#                 feature_matrix.parquet): used exactly as given | log1p = log1p-normalised values (e.g. log1p CP10k):
#                 Cleo centres and scales every column within the sample, as cleo_build_feature_matrix does
# Steps (params step):
#   check     every file, before anything is fitted; writes one row per checked item (CLEO-E120 to E123)
#   features  copy of the feature table  -> results/05_cleo/global/features/selected_features.tsv
#   prior     the prior edge list        -> results/05_cleo/global/prior/real/prior_edges.tsv (sources / n_sources
#             added when missing; rows otherwise unchanged)
#   matrix    one sample's matrix        -> results/05_cleo/sample/<s>/<s>.feature_matrix.parquet (columns in feature
#             table order; zscored values unchanged; log1p values centred + scaled, sd with n - 1)
suppressPackageStartupMessages({ library(data.table) })
source(file.path(snakemake@scriptdir, "..", "common", "cleo_errors.R"))
source(file.path(snakemake@scriptdir, "..", "common", "cleo_log.R"))
sm <- snakemake
con <- file(sm@log[[1]], open = "wt"); sink(con); sink(con, type = "message")
cleo_log_start(sm)
p <- sm@params
step <- as.character(p$step)
TYPES <- c("TF", "HVG", "Enhancer")
PEAK_RE <- "^chr[0-9A-Za-z]+_[0-9]+_[0-9]+$"
ZTOL <- 1e-6

need_file <- function(path, what) {
  if (is.null(path) || !length(path) || !nzchar(path)) cleo_fail("E120", sprintf("%s: no path given (config inputs.matrices)", what))
  if (!file.exists(path)) cleo_fail("E120", sprintf("%s not found: %s", what, path))
  if (file.info(path)$size == 0) cleo_fail("E120", sprintf("%s is empty: %s", what, path))
}

read_features <- function(path) {
  need_file(path, "feature table (inputs.matrices.features)")
  ft <- tryCatch(fread(path, sep = "\t", na.strings = c("", "NA")), error = function(e)
    cleo_fail("E121", sprintf("%s: cannot be read as a tab-separated table (%s)", path, conditionMessage(e))))
  miss <- setdiff(c("feature", "type"), names(ft))
  if (length(miss)) cleo_fail("E121", sprintf("%s: missing column(s) %s (found: %s)", path, paste(miss, collapse = ", "),
                                              paste(names(ft), collapse = ", ")))
  ft[, feature := as.character(feature)]
  if (!nrow(ft)) cleo_fail("E121", sprintf("%s: no rows", path))
  if (anyNA(ft$feature) || any(!nzchar(ft$feature))) cleo_fail("E121", sprintf("%s: empty feature name(s)", path))
  dup <- unique(ft$feature[duplicated(ft$feature)])
  if (length(dup)) cleo_fail("E121", sprintf("%s: %d feature(s) listed twice: %s", path, length(dup), paste(head(dup, 10), collapse = ", ")))
  bad <- ft[is.na(type) | !type %in% TYPES]
  if (nrow(bad)) cleo_fail("E121", sprintf("%s: %d feature(s) without a type TF / HVG / Enhancer: %s", path, nrow(bad),
                                           paste(head(sprintf("%s (%s)", bad$feature, bad$type), 10), collapse = ", ")))
  enh <- ft[type == "Enhancer"]$feature
  badn <- enh[!grepl(PEAK_RE, enh)]
  if (length(badn)) cleo_fail("E121", sprintf("%s: %d enhancer name(s) not of the form chr_start_end: %s", path, length(badn),
                                              paste(head(badn, 10), collapse = ", ")))
  if (sum(ft$type %in% c("TF", "HVG")) == 0 || !length(enh))
    cleo_fail("E121", sprintf("%s: the table needs genes (TF / HVG) and enhancers (has %d genes, %d enhancers)", path,
                              sum(ft$type %in% c("TF", "HVG")), length(enh)))
  ft
}

read_prior <- function(path, feats) {
  need_file(path, "prior edge list (inputs.matrices.prior_edges)")
  pe <- tryCatch(fread(path, sep = "\t", na.strings = c("", "NA"), colClasses = list(character = c("node_1", "node_2"))),
                 error = function(e) cleo_fail("E123", sprintf("%s: cannot be read as a tab-separated table (%s)", path, conditionMessage(e))))
  miss <- setdiff(c("node_1", "node_2"), names(pe))
  if (length(miss)) cleo_fail("E123", sprintf("%s: missing column(s) %s (found: %s)", path, paste(miss, collapse = ", "),
                                              paste(names(pe), collapse = ", ")))
  if (anyNA(pe$node_1) || anyNA(pe$node_2)) cleo_fail("E123", sprintf("%s: empty node name(s)", path))
  unknown <- setdiff(unique(c(pe$node_1, pe$node_2)), feats)
  if (length(unknown)) cleo_fail("E123", sprintf("%s: %d node(s) are not in the feature table: %s", path, length(unknown),
                                                 paste(head(unknown, 10), collapse = ", ")))
  self <- pe$node_1 == pe$node_2
  if (any(self)) cleo_fail("E123", sprintf("%s: %d self pair(s) (node_1 = node_2), e.g. %s", path, sum(self), pe$node_1[self][1]))
  key <- paste(pmin(pe$node_1, pe$node_2), pmax(pe$node_1, pe$node_2), sep = "|")
  dup <- unique(key[duplicated(key)])
  if (length(dup)) cleo_fail("E123", sprintf("%s: %d pair(s) listed twice (in either order): %s; give one row per pair with every source in 'sources'",
                                             path, length(dup), paste(head(dup, 5), collapse = ", ")))
  pe
}

read_matrix <- function(path, sample, feats, values) {
  need_file(path, sprintf("feature matrix of sample %s", sample))
  d <- tryCatch(as.data.frame(arrow::read_parquet(path)), error = function(e)
    cleo_fail("E122", sprintf("%s: cannot be read as parquet (%s)", path, conditionMessage(e))))
  if (!ncol(d) || names(d)[1] != "metacell")
    cleo_fail("E122", sprintf("%s: the first column must be 'metacell' (found '%s')", path, if (ncol(d)) names(d)[1] else ""))
  mc <- as.character(d$metacell)
  if (anyNA(mc) || any(!nzchar(mc)) || anyDuplicated(mc)) cleo_fail("E122", sprintf("%s: metacell names must be unique and non-empty", path))
  cols <- names(d)[-1]
  miss <- setdiff(feats, cols); extra <- setdiff(cols, feats)
  if (length(miss) || length(extra))
    cleo_fail("E122", sprintf("%s: the columns must be exactly the features of the feature table: %d missing (%s), %d not in the table (%s)",
                              path, length(miss), paste(head(miss, 5), collapse = ", "), length(extra), paste(head(extra, 5), collapse = ", ")))
  nonnum <- cols[!vapply(d[cols], is.numeric, logical(1))]
  if (length(nonnum)) cleo_fail("E122", sprintf("%s: non-numeric column(s): %s", path, paste(head(nonnum, 5), collapse = ", ")))
  M <- as.matrix(d[, feats, drop = FALSE]); storage.mode(M) <- "double"; rownames(M) <- mc
  n <- nrow(M)
  if (n < 3) cleo_fail("E122", sprintf("%s: %d metacell(s); at least 3 are needed", path, n))
  bad_na <- colnames(M)[colSums(!is.finite(M)) > 0]
  if (length(bad_na)) cleo_fail("E122", sprintf("%s: NA / non-finite values in %d feature(s): %s", path, length(bad_na), paste(head(bad_na, 5), collapse = ", ")))
  sds <- apply(M, 2, sd); bad_sd <- colnames(M)[sds < 1e-8]
  if (length(bad_sd)) cleo_fail("E122", sprintf("%s: constant in %d feature(s): %s", path, length(bad_sd), paste(head(bad_sd, 5), collapse = ", ")))
  if (values == "zscored") {
    dm <- max(abs(colMeans(M))); ds <- max(abs(sds - 1))
    if (dm > ZTOL || ds > ZTOL)
      cleo_fail("E122", sprintf("%s: inputs.matrices.values is zscored, but the columns are not centred and scaled (max |mean| %.3g, max |sd - 1| %.3g; tolerance %g). Use values: log1p for log1p-normalised values",
                                path, dm, ds, ZTOL))
  } else if (min(M) < 0) {
    cleo_fail("E122", sprintf("%s: inputs.matrices.values is log1p, but there are negative values (min %.4g). Use values: zscored for centred + scaled matrices",
                              path, min(M)))
  }
  list(M = M, n = n, p = ncol(M), order_same = identical(cols, feats))
}

feats_of <- function() read_features(p$features)$feature

if (step == "check") {
  ft <- read_features(p$features); feats <- ft$feature
  rows <- list(data.table(item = "feature table", file = p$features, status = "OK",
                          detail = sprintf("%d features: %s", nrow(ft), paste(sprintf("%s %d", names(table(ft$type)), as.integer(table(ft$type))), collapse = ", "))))
  if (isTRUE(p$real_prior)) {
    pe <- read_prior(p$prior_edges, feats)
    rows[[length(rows) + 1]] <- data.table(item = "prior edge list", file = p$prior_edges, status = "OK",
                                           detail = sprintf("%d prior pairs among the features", nrow(pe)))
  } else {
    rows[[length(rows) + 1]] <- data.table(item = "prior edge list", file = "", status = "not used",
                                           detail = "no real-prior arm in cleo.arms.priors")
  }
  smp <- as.character(unlist(p$samples)); paths <- as.character(unlist(p$matrix_paths))
  for (i in seq_along(smp)) {
    r <- read_matrix(paths[i], smp[i], feats, p$values)
    rows[[length(rows) + 1]] <- data.table(item = sprintf("matrix %s", smp[i]), file = paths[i], status = "OK",
                                           detail = sprintf("%d metacells x %d features; values %s%s", r$n, r$p, p$values,
                                                            if (r$order_same) "" else "; columns reordered to the feature table"))
    cleo_log_count(sprintf("sample %s: metacells x features", smp[i]), n = sprintf("%d x %d", r$n, r$p))
  }
  out <- rbindlist(rows)
  fwrite(out, sm@output[[1]], sep = "\t")
  cat(sprintf("INFO   entry_point matrices: %d samples checked, values %s\n", length(smp), p$values))
} else if (step == "features") {
  read_features(p$features)
  ok <- file.copy(p$features, sm@output[[1]], overwrite = TRUE)
  if (!ok) cleo_fail("E120", sprintf("could not copy %s to %s", p$features, sm@output[[1]]))
  cleo_log_count("features imported (file copied unchanged)", n = length(feats_of()))
} else if (step == "prior") {
  feats <- feats_of()
  pe <- read_prior(p$prior_edges, feats)
  if (all(c("sources", "n_sources") %in% names(pe))) {
    ok <- file.copy(p$prior_edges, sm@output[[1]], overwrite = TRUE)
    if (!ok) cleo_fail("E120", sprintf("could not copy %s to %s", p$prior_edges, sm@output[[1]]))
    cat("INFO   prior edge list has sources and n_sources: file copied unchanged\n")
  } else {
    if (!"sources" %in% names(pe)) pe[, sources := "user"]
    pe[, n_sources := lengths(strsplit(as.character(sources), ",", fixed = TRUE))]
    fwrite(pe[, .(node_1, node_2, sources, n_sources)], sm@output[[1]], sep = "\t")
    cat("INFO   prior edge list without sources / n_sources: columns added (sources 'user' when missing)\n")
  }
  cleo_log_count("prior pairs imported", n = nrow(pe))
} else if (step == "matrix") {
  feats <- feats_of()
  r <- read_matrix(p$matrix, sm@wildcards$sample, feats, p$values)
  M <- r$M
  if (p$values == "log1p") {
    Z <- scale(M, center = TRUE, scale = TRUE); attr(Z, "scaled:center") <- NULL; attr(Z, "scaled:scale") <- NULL
    if (max(abs(colMeans(Z))) > 1e-8 || max(abs(apply(Z, 2, sd) - 1)) > 1e-8)
      cleo_fail("E901", sprintf("%s: scaling check failed", sm@wildcards$sample))
    M <- Z
    cat("INFO   values log1p: every column centred and scaled within the sample (sd with n - 1)\n")
  } else {
    cat("INFO   values zscored: values used exactly as given\n")
  }
  out <- data.frame(metacell = rownames(M), M, check.names = FALSE, stringsAsFactors = FALSE)
  arrow::write_parquet(out, sm@output[[1]])
  cleo_log_count(sprintf("%s: metacells x features", sm@wildcards$sample), n = sprintf("%d x %d", r$n, r$p))
} else {
  cleo_fail("E999", sprintf("unknown step %s", step))
}
cleo_log_done(sm)
