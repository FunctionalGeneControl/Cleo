# cleo_build_feature_matrix — ONE sample: metacells x selected features, centred + scaled within the sample.
# Port of Skin featureMatrix.R:45-72 (assays RNA / ATAC, layer "data" = log1p CP10k over the full feature universe;
# per-sample scale(), sd with n - 1). Here: X of {sample}.variable.h5mu, which IS that log1p CP10k (made in module
# 02 over ALL features, kept unchanged by module 03's subset; subset_metacells.py:7-10), read as float64 (X is float32 on
# disk, so values carry ~1e-7 storage noise). Counts are not used: the subset object keeps them only for the variable
# features, so CP10k totals over all features cannot be recomputed from it.
# Features are matched by NAME (genes in mod/rna, enhancers in mod/atac); columns in selected_features.tsv
# order; rows in the object's metacell order (RNA and ATAC obs must be identical, module 02 join). A missing, NA or
# constant (sd < 1e-8) feature stops the run (E501, naming the features and the sample): no dummy columns, ever.
# Logs: metacells vs features (n / p), detection min / median and features detected in < 10 % of metacells
# (Skin :64-67). Output: parquet, first column "metacell", then one double column per feature.
# Env: envs/prior.yaml (rhdf5, Matrix, arrow, data.table). No random step (seed set anyway).
suppressPackageStartupMessages({ library(data.table) })
source(file.path(snakemake@scriptdir, "..", "common", "cleo_errors.R"))
source(file.path(snakemake@scriptdir, "..", "common", "cleo_log.R"))
source(file.path(snakemake@scriptdir, "..", "common", "read_h5mu.R"))
sm <- snakemake
con <- file(sm@log[[1]], open = "wt"); sink(con); sink(con, type = "message")
cleo_log_start(sm)
set.seed(as.integer(sm@params$seed))
smp <- sm@wildcards$sample
ft <- fread(sm@input$features, sep = "\t", na.strings = c("", "NA"))
if (!all(c("feature", "type") %in% names(ft)) || anyDuplicated(ft$feature))
  cleo_fail("E501", sprintf("%s: needs unique features with columns feature, type", sm@input$features))
genes <- ft[type != "Enhancer"]$feature; peaks <- ft[type == "Enhancer"]$feature
r <- cleo_read_h5mu_X(sm@input$mc, "rna"); a <- cleo_read_h5mu_X(sm@input$mc, "atac")
if (!identical(r$metacells, a$metacells))
  cleo_fail("E501", sprintf("%s: the RNA and ATAC metacells differ (%d vs %d, or another order); module 02 joins them", smp,
                            length(r$metacells), length(a$metacells)))
miss <- c(setdiff(genes, r$features), setdiff(peaks, a$features))
if (length(miss)) cleo_fail("E501", sprintf("%s: %d selected features are not in the sample's object: %s", smp, length(miss),
                                            paste(head(miss, 10), collapse = ", ")))
M <- cbind(t(as.matrix(r$X[genes, , drop = FALSE])), t(as.matrix(a$X[peaks, , drop = FALSE])))[, ft$feature, drop = FALSE]
storage.mode(M) <- "double"
n <- nrow(M); pf <- ncol(M)
cleo_log_count(sprintf("%s: metacells x features (n / p = %.2f; ridge handles p > n, FS-4)", smp, n / pf), n = sprintf("%d x %d", n, pf))
bad_na <- colnames(M)[colSums(!is.finite(M)) > 0]
sds <- apply(M, 2, sd); bad_sd <- colnames(M)[!is.finite(sds) | sds < 1e-8]
if (length(bad_na) || length(bad_sd))
  cleo_fail("E501", sprintf("%s: NA / non-finite in %d features (%s); constant in %d features (%s)", smp, length(bad_na),
                            paste(head(bad_na, 5), collapse = ", "), length(bad_sd), paste(head(bad_sd, 5), collapse = ", ")))
det <- colMeans(M > 0)
cat(sprintf("INFO   detection (fraction of metacells > 0): min %.3f | median %.3f | features detected in < 10 %% of metacells: %d\n",
            min(det), stats::median(det), sum(det < 0.10)))
cat(sprintf("INFO   X range %.4g .. %.4g (log1p CP10k expected: >= 0)\n", min(M), max(M)))
Z <- scale(M, center = TRUE, scale = TRUE); attr(Z, "scaled:center") <- NULL; attr(Z, "scaled:scale") <- NULL
if (max(abs(colMeans(Z))) > 1e-8 || max(abs(apply(Z, 2, sd) - 1)) > 1e-8) cleo_fail("E901", sprintf("%s: scaling check failed", smp))
out <- data.frame(metacell = rownames(Z), Z, check.names = FALSE, stringsAsFactors = FALSE)
arrow::write_parquet(out, sm@output[[1]])
cleo_log_done(sm)
