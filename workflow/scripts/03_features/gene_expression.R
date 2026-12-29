# Rule feat_gene_expression: per-sample MEAN expression of every gene, for the identity-TF rule
# (features.identity_tfs; run only when it is enabled).
# From the metacell .h5mu raw RNA counts (the same reader as feat_rank_genes): log1p CP10k per metacell = log1p(count /
# the metacell's total over ALL genes x 1e4), computed in float64 (= module 02's X, normalize_total(1e4) + log1p; the
# stored X is float32: the largest difference to it is logged). Per gene: n_detected (metacells with count > 0), mean
# and variance (n - 1) of log1p CP10k over the sample's metacells, constant (TRUE when every metacell has the same value:
# such a gene could never be a feature, E501). Every gene of the object is listed; the ranking among the genes that pass
# detection is done across samples in feat_combine_genes (cleo_identity_tfs, features_lib.R). No random step.

log_path <- snakemake@log[[1]]
dir.create(dirname(log_path), recursive = TRUE, showWarnings = FALSE)
con <- file(log_path, open = "wt")
sink(con, split = TRUE); sink(con, type = "message")
on.exit({ try(sink(type = "message"), silent = TRUE); try(sink(), silent = TRUE); try(close(con), silent = TRUE) }, add = TRUE)

common <- file.path(snakemake@scriptdir, "..", "common")
source(file.path(common, "cleo_errors.R")); source(file.path(common, "cleo_log.R")); source(file.path(common, "read_h5mu.R"))
source(file.path(snakemake@scriptdir, "features_lib.R"))
cleo_log_start(snakemake)
set.seed(as.integer(snakemake@params[["seed"]]))
suppressPackageStartupMessages(library(Matrix))

sample <- snakemake@wildcards[["sample"]]
x <- cleo_read_h5mu_counts(snakemake@input[["mc"]], "rna")
cnt <- x$counts
n_mc <- ncol(cnt)
cleo_log_count(sprintf("%s: metacells x genes in the object", sample), n = sprintf("%d x %d", n_mc, nrow(cnt)))
tot <- Matrix::colSums(cnt)
if (any(tot == 0)) cat(sprintf("NOTE   %s: %d metacell(s) with 0 RNA counts (their log1p CP10k is 0 for every gene)\n", sample, sum(tot == 0)))
sc <- ifelse(tot > 0, 1e4 / tot, 0)
lx <- methods::as(cnt, "dgCMatrix")
lx@x <- log1p(lx@x * sc[rep.int(seq_len(n_mc), diff(lx@p))])           # columns = metacells
m <- Matrix::rowMeans(lx)
ss <- Matrix::rowSums(lx^2)
v <- if (n_mc > 1) pmax((ss - n_mc * m^2) / (n_mc - 1), 0) else rep(0, length(m))
# constant over the metacells: no non-zero value, or non-zero everywhere with max == min (exact, not via the variance)
tl <- Matrix::t(lx)                                                         # columns = genes
nnz <- diff(tl@p)
gi <- factor(rep.int(seq_len(ncol(tl)), nnz), levels = seq_len(ncol(tl)))
mx <- vapply(split(tl@x, gi), function(z) if (length(z)) max(z) else 0, numeric(1))
mn <- vapply(split(tl@x, gi), function(z) if (length(z)) min(z) else 0, numeric(1))
const <- nnz == 0 | (nnz == n_mc & mx == mn)
res <- data.frame(feature = rownames(cnt), n_detected = as.integer(Matrix::rowSums(cnt > 0)), mean_log1p_cp10k = as.numeric(m),
                  var_log1p_cp10k = as.numeric(v), constant = as.logical(const), stringsAsFactors = FALSE, check.names = FALSE)
res <- res[order(cleo_c_rank(res$feature)), , drop = FALSE]
rownames(res) <- NULL

# The stored X (module 02, float32): how far the recomputed values are from it (a check of the formula, report only).
hl <- rhdf5::h5ls(snakemake@input[["mc"]], recursive = TRUE)
has_x <- any(hl$group == "/mod/rna" & hl$name == "X")            # cleo_read_h5mu_X stops the run when X is missing
xs <- if (has_x) cleo_read_h5mu_X(snakemake@input[["mc"]], "rna")$X else NULL
if (!is.null(xs) && identical(dim(xs), dim(lx))) {
  cat(sprintf("REPORT %s: largest |recomputed log1p CP10k - stored X| = %.3g (X is float32); largest |mean difference| = %.3g\n", sample,
              max(abs(lx - xs)), max(abs(m - Matrix::rowMeans(xs)))))
} else cat(sprintf("NOTE   %s: stored X not compared (not readable or other shape)\n", sample))
cleo_log_count(sprintf("%s: genes with count > 0 in >= 1 metacell / constant over the metacells", sample),
               n = sprintf("%d / %d", sum(res$n_detected > 0), sum(res$constant)))
cleo_write_tsv(res, snakemake@output[[1]])
cleo_log_done(snakemake)
