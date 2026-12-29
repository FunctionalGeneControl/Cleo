# Rules feat_rank_genes (modality rna) and feat_rank_peaks (modality atac): per-sample variability statistics.
# Module 03 port.
#
# Port of Skin calcHVGs.R:43-75 / calcHVPs.R:45-84 (Skin = reference):
#   counts <- GetAssayData(sobj, layer = "counts"); pct_detected <- rowSums(counts > 0) / ncol(counts)
#   keep pct_detected >= 0.10; FindVariableFeatures(vst) on the kept features; write the VST table
# Changes, all decided: the counts are read from the metacell .h5mu (rhdf5, names unchanged); the 10 % is a
# config key (features.min_detected_fraction) applied as a whole number of metacells; ALL features
# of the object are written (not-kept ones with NA statistics and percentile 0), so the combine step can see each
# sample's full feature list; peaks are ranked over ALL detected peaks, the ENCODE filter comes later in
# feat_combine_peaks. No plots (the per-sample UMAP feature plots are dropped). No random step; the seed is
# set anyway.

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
suppressPackageStartupMessages({ library(Matrix); library(Seurat) })
cat(sprintf("INFO   R %s | Seurat %s | SeuratObject %s | rhdf5 %s\n", getRversion(), packageVersion("Seurat"),
            packageVersion("SeuratObject"), packageVersion("rhdf5")))

sample <- snakemake@wildcards[["sample"]]
modality <- snakemake@params[["modality"]]
min_fraction <- as.numeric(snakemake@params[["min_detected_fraction"]])
what <- if (modality == "rna") "genes" else "peaks"

x <- cleo_read_h5mu_counts(snakemake@input[["mc"]], modality)
# Universe size in the log: the detection filter, the VST fit and the percentiles all depend on it.
cleo_log_count(sprintf("%s: metacells x %s in the object (= the feature universe)", sample, what),
               n = sprintf("%d x %d", ncol(x$counts), nrow(x$counts)))

r <- if (modality == "rna") {
  cleo_rank_features(x$counts, min_fraction, n_top = as.integer(snakemake@params[["n_hvg"]]))
} else {
  cleo_rank_features(x$counts, min_fraction, top_percent = as.numeric(snakemake@params[["top_percent"]]))
}
cat(sprintf("INFO   detection rule: detected (count > 0) in >= %d of %d metacells (fraction %s; the same as Skin's n / %d >= %s)\n",
            r$k_min, r$n_metacells, format(min_fraction), r$n_metacells, format(min_fraction)))
cleo_log_count(sprintf("%s: %s detected in >= %d metacells", sample, what, r$k_min), before = nrow(x$counts), after = r$n_kept)
n_edge <- sum(r$table$n_detected == r$k_min)
cat(sprintf("REPORT %s exactly at the detection boundary (%d metacells, kept): %d\n", what, r$k_min, n_edge))
if (r$n_kept == 0)
  cleo_fail("E401", sprintf("%s: no %s detected in >= %d of %d metacells", sample, what, r$k_min, r$n_metacells))

t <- r$table
k <- t[t$passed_detection, ]
cleo_log_count(sprintf("%s: %s in this sample's own top list (diagnostic only; the final list is made across samples)", sample, what),
               n = sum(k$selected_in_sample))
cat(sprintf("REPORT median mean count: own top list %.4g | rest %.4g\n", stats::median(k$mean[k$selected_in_sample]),
            stats::median(k$mean[!k$selected_in_sample])))
cat(sprintf("REPORT Spearman rho between mean and standardised variance (kept %s): %.3f\n", what,
            stats::cor(k$mean, k$variance_standardized, method = "spearman")))
cat(sprintf("REPORT tied standardised variances among kept %s: %d values shared by more than one feature\n", what,
            sum(duplicated(k$variance_standardized) | duplicated(k$variance_standardized, fromLast = TRUE))))

cleo_write_tsv(t, snakemake@output[[1]])
cleo_log_done(snakemake)
