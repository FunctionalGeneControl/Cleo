# Rule feat_combine_peaks: the variable ENCODE enhancer-like peaks of the run.
# Module 03 port.
#
# Port of Skin UnionHVPs.R:35-72 + FilterPeakCatalogue.R:42-53 (+ the bedtools step, nested_dict.smk:16-19), in Skin's
# order: rank ALL detected peaks per sample (rank_features.R) -> combined = min across samples -> keep the top
#   n = ceiling(#peaks detected in EVERY sample x hvp_top_percent / 100)        (UnionHVPs.R:50)
# -> keep the peaks that overlap (>= 1 base, BED half-open) at least one ENCODE cCRE whose class contains "ELS"
#   (pELS and dELS, the "> 2 kb from a TSS" distal filter belongs to module 05, not here).
# Peak coordinates come from the peak-set BED (peak_set(): raw entry = 02_metacells/global/atac/peaks.bed), joined by
# NAME (column 4) to the metacell objects' peak names, never parsed from the names (names are chr_start_end
# with a 1-based start; the Skin reproduction uses GRETA's chr-start-end names with start = GRETA's number).
# Outputs: the selected ELS peaks with scores and their cCRE annotation (module 04/05 read these), and every
# peak of the peak set with its scores and flags.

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
suppressPackageStartupMessages({ library(GenomicRanges); library(data.table) })

samples <- as.character(unlist(snakemake@params[["samples"]]))
paths <- as.character(unlist(snakemake@input[["ranks"]]))
top_percent <- as.numeric(snakemake@params[["top_percent"]])
rank_method <- as.character(snakemake@params[["rank_method"]])
if (length(paths) != length(samples)) cleo_fail("E901", "number of rank tables != number of samples")
if (length(samples) == 1)
  cat("[CLEO] NOTE: one sample in this run: its own percentiles are the combined score (nothing to combine; F-7)\n")

num <- c("n_detected", "pct_detected", "mean", "variance", "variance_expected", "variance_standardized", "percentile")
tables <- setNames(lapply(paths, cleo_read_tsv, numeric_cols = num, logical_cols = c("passed_detection", "selected_in_sample")), samples)

# One peak set for every sample (CLEO-E113, as the h5mu entry rule says).
universe <- tables[[1]]$feature
for (s in samples[-1]) if (!identical(sort(tables[[s]]$feature, method = "radix"), sort(universe, method = "radix")))
  cleo_fail("E113", sprintf("%s and %s have different peaks in their metacell objects (%d vs %d)", samples[1], s,
                            length(universe), nrow(tables[[s]])))

# Peak coordinates by name from the peak-set BED.
bed <- fread(snakemake@input[["peaks"]], header = FALSE, sep = "\t", colClasses = list(character = 1), showProgress = FALSE)
if (ncol(bed) < 4)
  cleo_fail("E404", sprintf("%s has %d columns: a 4th column with the peak names used in the metacell objects is needed", snakemake@input[["peaks"]], ncol(bed)))
bed <- data.frame(chr = bed[[1]], start0 = as.numeric(bed[[2]]), end = as.numeric(bed[[3]]), name = as.character(bed[[4]]),
                  stringsAsFactors = FALSE)
if (anyDuplicated(bed$name)) cleo_fail("E404", sprintf("%s: duplicated peak names, e.g. %s", snakemake@input[["peaks"]], bed$name[anyDuplicated(bed$name)]))
miss <- setdiff(universe, bed$name)
if (length(miss))
  cleo_fail("E404", sprintf("%d of %d peak names in the metacell objects are not in the peak-set BED %s (e.g. object '%s'; BED '%s')",
                            length(miss), length(universe), snakemake@input[["peaks"]], miss[1], bed$name[1]))
cleo_log_count("peaks: in the peak-set BED / in the metacell objects", n = sprintf("%d / %d", nrow(bed), length(universe)))

cmb <- cleo_combine(tables, rank_method)
cleo_log_count("peaks per sample passing detection",
               n = paste(sprintf("%s %d", samples, sapply(tables, function(t) sum(t$passed_detection))), collapse = " | "))
cleo_log_count("peaks passing detection in EVERY sample (the denominator of hvp_top_percent) / in any sample",
               n = sprintf("%d / %d", cmb$n_detected_all, sum(rowSums(cmb$detected) > 0)))
n_top <- ceiling(cmb$n_detected_all * top_percent / 100)   # Skin UnionHVPs.R:50
if (n_top == 0) cleo_fail("E401", "no peak passes detection in every sample, so the top-percent list is empty")
top <- cmb$order[seq_len(n_top)]
cut <- min(cmb$combined[top])
cleo_log_count(sprintf("variable peaks before the ENCODE filter (top %s %% of %d, %s percentile across samples)", format(top_percent),
                       cmb$n_detected_all, rank_method), n = n_top)
cat(sprintf("REPORT lowest combined percentile kept: %.4f\n", cut))
n_tie <- sum(cmb$combined == cut & cmb$mean_pct == cmb$mean_pct[top[n_top]])
if (n_tie > 1) cat(sprintf("REPORT %d peaks tie with the last kept peak on both scores; the C-locale name order decides (F-11)\n", n_tie))

cc <- cleo_read_ccres(snakemake@input[["ccres"]], as.character(snakemake@params[["ccres_md5_unzipped"]]))   # E405 if damaged / md5 differs
cleo_log_count("ENCODE cCREs in the file / of an ELS class (pELS or dELS)", n = sprintf("%d / %d", nrow(cc), sum(grepl("ELS", cc$ccre_type, fixed = TRUE))))
pk <- bed[match(cmb$features, bed$name), c("chr", "start0", "end")]
rownames(pk) <- NULL
ov <- cleo_ccre_overlap(pk, cc)
rownames(ov) <- cmb$features
final <- top[ov[top, "has_ELS"]]
cleo_log_count("variable peaks overlapping an ENCODE ELS cCRE (>= 1 base)", before = n_top, after = length(final))
if (length(final) == 0) cleo_fail("E401", "none of the variable peaks overlaps an ENCODE enhancer-like (ELS) cCRE")
o <- ov[final, ]
cat(sprintf("REPORT make-up of the %d kept peaks: overlap a dELS %d | a pELS %d | pELS but no dELS %d | also a PLS %d\n",
            length(final), sum(o$has_dELS), sum(o$has_pELS), sum(o$has_pELS & !o$has_dELS), sum(o$has_PLS)))
cat(sprintf("REPORT all peaks detected in any sample that overlap an ELS cCRE: %d of %d\n",
            sum(ov$has_ELS & rowSums(cmb$detected) > 0), sum(rowSums(cmb$detected) > 0)))

cleo_log_spearman(cleo_pairwise_spearman(tables), "peaks")
cleo_log_own_tops(tables, top, "peaks (before the ENCODE filter)")

pc <- as.data.frame(cmb$pct, check.names = FALSE); names(pc) <- paste0("pct_", samples)
all_tab <- data.frame(feature = cmb$features, pk, n_samples_detected = as.integer(rowSums(cmb$detected)),
                      combined = cmb$combined, mean_pct = cmb$mean_pct, pc, ov, stringsAsFactors = FALSE, check.names = FALSE)
all_tab$selected_top <- all_tab$feature %in% top
all_tab$selected_final <- all_tab$feature %in% final
all_tab <- all_tab[match(cmb$order, all_tab$feature), ]
all_tab$rank <- seq_len(nrow(all_tab))
rownames(all_tab) <- NULL
sel_tab <- all_tab[match(final, all_tab$feature),
                   c("feature", "rank", "chr", "start0", "end", "combined", "mean_pct", names(pc), "n_ccres", "ccre_ids", "ccre_types",
                     "has_dELS", "has_pELS", "has_PLS")]

cleo_write_tsv(sel_tab, snakemake@output[["peaks"]])
cleo_write_tsv(all_tab[, c("feature", "rank", "chr", "start0", "end", "n_samples_detected", "combined", "mean_pct", names(pc), "n_ccres",
                           "has_ELS", "has_dELS", "has_pELS", "has_PLS", "selected_top", "selected_final")],
               snakemake@output[["ranking"]])
cleo_ranking_plot(all_tab, cut, snakemake@output[["plot"]], "peaks", samples, top)
cleo_log_done(snakemake)
