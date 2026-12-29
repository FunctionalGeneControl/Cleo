# Rule prior_build_network: the run's prior network over ALL peaks of the peak set (before the restriction to the data).
# Module 04 port.
#
# Port of SKIN prior_network/{detectgeneralPNMethods,prepValr,prepRP,valr_pn,cleanvalr}.R + the union part of
# CreatePriorNet.R:52-68, 101-114:
#   1. general prior (prebuilt per-tissue parquet, or prior.user_parquet): checked row by row (E407); every region is
#      replaced by the name of every peak it overlaps (>= 1 base, BED half-open), in the column that held it;
#   2. with prior.tss_layer.enabled (default), the general prior's own "TSS±25kb" rows are DROPPED (counted) and the
#      in-pipeline layer of prior_tss_links is used instead (no double counting);
#   3. prior.drop_methods: layers of the general prior left out (e.g. Genehancer: licence); counted;
#   4. + the motif edges of prior_scan_motifs (node_1 = TF, node_2 = peak);
#   5. exact duplicates removed within each method; cross-method duplicates kept (not weights).
# Output: prior_network.tsv.gz (node_1, node_2, method). W401 for a layer with 0 rows on this peak set.

log_path <- snakemake@log[[1]]
dir.create(dirname(log_path), recursive = TRUE, showWarnings = FALSE)
con <- file(log_path, open = "wt")
sink(con, split = TRUE); sink(con, type = "message")
on.exit({ try(sink(type = "message"), silent = TRUE); try(sink(), silent = TRUE); try(close(con), silent = TRUE) }, add = TRUE)

common <- file.path(snakemake@scriptdir, "..", "common")
source(file.path(common, "cleo_errors.R")); source(file.path(common, "cleo_log.R")); source(file.path(common, "cleo_tables.R"))
source(file.path(snakemake@scriptdir, "..", "03_features", "features_lib.R"))
source(file.path(snakemake@scriptdir, "prior_lib.R"))
cleo_log_start(snakemake)
set.seed(as.integer(snakemake@params[["seed"]]))
suppressPackageStartupMessages({ library(GenomicRanges); library(data.table) })

tss_on <- isTRUE(as.logical(snakemake@params[["tss_layer"]]))
peaks <- cleo_read_peak_bed(snakemake@input[["peaks"]])
cleo_log_count("peaks of the peak set (the general prior is mapped onto all of them)", n = nrow(peaks))

# the general prior's md5 vs resources/manifest.yaml (params general_md5 = the manifest md5 for
# prior.source zenodo; "user" = a user parquet, nothing recorded to check; absent = caller passes none, no check).
# Checked BEFORE the file is read. Mismatch = CLEO-E415 (fail hard); manifest md5 "TODO" = CLEO-W406 (warn, continue).
gp_md5 <- unname(tools::md5sum(snakemake@input[["general"]]))
cat(sprintf("INFO   general prior %s: md5 %s\n", snakemake@input[["general"]], gp_md5))
want <- snakemake@params[["general_md5"]]
if (!is.null(want)) {
  want <- tolower(as.character(want))
  if (want == "user") {
    cat("INFO   general prior: prior.source user, no manifest md5 to check\n")
  } else if (want == "todo" || !nzchar(want)) {
    cleo_warn("W406", sprintf("%s: md5 %s (manifest md5: TODO)", snakemake@input[["general"]], gp_md5))
  } else if (gp_md5 != want) {
    cleo_fail("E415", sprintf("%s: md5 %s, but resources/manifest.yaml records %s", snakemake@input[["general"]], gp_md5, want))
  } else cat(sprintf("INFO   general prior md5 = resources/manifest.yaml (%s): checked\n", want))
}
gp <- cleo_read_general_prior(snakemake@input[["general"]])
drop <- as.character(unlist(snakemake@params[["drop_methods"]]))
for (m in drop) {
  cat(sprintf("REPORT prior.drop_methods: %d '%s' rows of the general prior left out\n", sum(gp$method == m), m))
  if (!m %in% gp$method) cleo_warn("W407", sprintf("prior.drop_methods: the general prior has no method '%s' (methods: %s)", m, paste(sort(unique(gp$method)), collapse = ", ")))
}
gp <- gp[!method %in% drop]
n_gen <- gp[, .N, by = method]
if (tss_on) {
  n_tss <- sum(gp$method == TSS_LABEL)
  cat(sprintf("REPORT prior.tss_layer.enabled: %d '%s' rows of the general prior dropped (the in-pipeline layer of prior_tss_links is used instead)\n", n_tss, TSS_LABEL))
  gp <- gp[method != TSS_LABEL]
} else cat(sprintf("NOTE   prior.tss_layer.enabled is false: the general prior's own '%s' rows are used (%d rows)\n", TSS_LABEL, sum(gp$method == TSS_LABEL)))
mapped <- cleo_map_regions(gp, peaks)

layers <- list(mapped)
if (tss_on) layers[[length(layers) + 1]] <- cleo_read_prior_tsv(snakemake@input[["tss"]])
mh <- data.table::as.data.table(arrow::read_parquet(snakemake@input[["motifs"]]))
layers[[length(layers) + 1]] <- mh[, .(node_1 = tf, node_2 = peak, method)]
pn <- unique(rbindlist(layers, use.names = TRUE))                       # within-method de-duplication (CreatePriorNet.R:101-114)

methods <- sort(unique(c(n_gen$method, pn$method)), method = "radix")
for (m in methods) {
  a <- n_gen[method == m, N]; a <- if (length(a)) a else 0L
  src <- if (m == TSS_LABEL && tss_on) "prior_tss_links" else if (m %in% n_gen$method) "general prior" else "motif scan"
  cleo_log_count(sprintf("%s (%s): rows in the general prior | on this peak set, de-duplicated", m, src), n = sprintf("%d | %d", a, sum(pn$method == m)))
  if (sum(pn$method == m) == 0) cleo_warn("W401", sprintf("%s has 0 rows on this peak set", m))
}
cleo_log_count("prior network rows (all methods) | unique pairs", n = sprintf("%d | %d", nrow(pn), nrow(unique(pn[, .(a = pmin(node_1, node_2), b = pmax(node_1, node_2))]))))
pn <- pn[order(cleo_c_rank(method), cleo_c_rank(node_1), cleo_c_rank(node_2))]
cleo_write_table(pn, snakemake@output[[1]], "every prior layer has 0 rows on this peak set, CLEO-W401", sep = "\t")   # 0 rows: "# CLEO: ..." line
cleo_log_done(snakemake)
