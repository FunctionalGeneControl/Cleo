# cleo_select_features — the run's ONE feature set (all samples, all groups, all prior arms and fit modes use it, so the
# 2 x 2 comparison is on identical features): every TF (module 04) + target genes + their distal enhancers, budget
# features.max_features. Logic = select_lib.R (= Skin featureSelection.R:83-203 + see there).
# Inputs: module 03 variable_genes.tsv / variable_peaks.tsv (combined score + pct_<sample> per sample; peaks with BED
# chr, start0, end), module 04 tfs.tsv and prior_network.data.tsv.gz (support flags: they ORDER a target's enhancers
# only; GeneHancer: counts only in this log), and the frozen TSS table (resource tss_annotation_hg38, its
# decompressed md5 is checked, E413). The h5mu files are not read: the "detected in every sample" check (E411) uses the
# pct_<sample> columns (a feature not ranked in a sample has percentile 0 there).
# Outputs: selected_features.tsv (feature, type TF|HVG|Enhancer, order = matrix column order, is_target, forced,
# combined, n_enhancers, n_targets, chr, start0, end), enhancer_gene_pairs.tsv (Skin selected_gene_enhancer_pairs.csv),
# candidate_pairs.tsv.gz (Skin candidate_gene_enhancer_pairs.csv + selected flag). No random step (seed set anyway).
# Env: envs/prior.yaml (GenomicRanges, data.table, yaml); fread() never reads .gz here (no R.utils in the envs).
suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })
source(file.path(snakemake@scriptdir, "..", "common", "cleo_errors.R"))
source(file.path(snakemake@scriptdir, "..", "common", "cleo_log.R"))
source(file.path(snakemake@scriptdir, "select_lib.R"))
sm <- snakemake
con <- file(sm@log[[1]], open = "wt"); sink(con); sink(con, type = "message")
cleo_log_start(sm)
invisible(Sys.setlocale("LC_COLLATE", "C"))
p <- sm@params
set.seed(as.integer(p$seed))

# ---- the frozen TSS table: present, the recorded content, the expected columns (E413) -------------------------
tss_path <- sm@input$tss
if (!file.exists(tss_path) || file.info(tss_path)$size == 0)
  cleo_fail("E413", sprintf("%s is missing or empty (the automatic download is not ported yet)", tss_path))
plain <- tempfile(fileext = ".tsv")
ok <- tryCatch({ inn <- gzfile(tss_path, "rb"); out <- file(plain, "wb")
                 repeat { b <- readBin(inn, "raw", 1e7); if (!length(b)) break; writeBin(b, out) }
                 close(inn); close(out); TRUE }, warning = function(w) conditionMessage(w), error = function(e) conditionMessage(e))
if (!isTRUE(ok)) cleo_fail("E413", sprintf("%s could not be read completely (%s)", tss_path, ok))
md5 <- unname(tools::md5sum(plain))
cat(sprintf("INFO   TSS table %s: md5 of the content %s (recorded %s)\n", tss_path, md5, p$tss_md5_unzipped))
if (!identical(md5, as.character(p$tss_md5_unzipped)))
  cleo_fail("E413", sprintf("%s: content md5 %s, but resources/manifest.yaml records %s", tss_path, md5, p$tss_md5_unzipped))
tss_tab <- fread(plain, sep = "\t", colClasses = c(chr = "character", tss = "integer", strand = "character",
                                                  entrez_id = "character", gene = "character"), na.strings = "NA")
unlink(plain)
if (!all(c("chr", "tss", "strand", "gene") %in% names(tss_tab)) || !nrow(tss_tab))
  cleo_fail("E413", sprintf("%s: columns chr, tss, strand, gene expected", tss_path))
cleo_log_count("TSS table: transcript TSSs / with a gene symbol", n = sprintf("%d / %d", nrow(tss_tab), sum(!is.na(tss_tab$gene))))

# ---- inputs ----------------------------------------------------------------------------------------------------------
rd <- function(f) fread(f, sep = "\t", na.strings = c("", "NA"))
genes <- rd(sm@input$genes); peaks <- rd(sm@input$peaks)
peaks[, chr := as.character(chr)]
tf_tab <- rd(sm@input$tfs)
tfs <- tf_tab$feature
id_tfs <- if ("identity_tf" %in% names(tf_tab)) tf_tab$feature[as.character(tf_tab$identity_tf) == "TRUE"] else character(0)
pn <- utils::read.delim(sm@input$prior, colClasses = "character", na.strings = character(0), check.names = FALSE,
                        quote = "", comment.char = "", encoding = "UTF-8")
if (!all(c("node_1", "node_2", "method") %in% names(pn))) cleo_fail("E407", sprintf("%s: columns node_1, node_2, method expected", sm@input$prior))
pn <- as.data.table(pn)[, .(node_1, node_2, method)]
samples <- unlist(p$samples)
cleo_log_count("variable genes / variable ELS peaks / TFs / samples", n = sprintf("%d / %d / %d / %d", nrow(genes), nrow(peaks), length(tfs), length(samples)))
# identity TFs (features.identity_tfs): TFs like the others (always features, inside the budget)
cat(sprintf("INFO   identity TFs among the TFs (module 03 features.identity_tfs; always features like every TF): %d%s\n", length(id_tfs),
            if (length(id_tfs)) paste0(" = ", paste(id_tfs, collapse = ", ")) else ""))
# GeneHancer licence: counts per method only, never rows
cat("INFO   prior rows at data level per method:", paste(names(table(pn$method)), table(pn$method), collapse = " | "), "\n")

r <- cleo_select(genes, peaks, tfs, pn, tss_tab, samples, window = as.numeric(p$window_bp), n_targets = as.integer(p$n_targets),
                 min_score = as.numeric(p$min_enhancer_score), max_features = as.integer(p$max_features),
                 force_include = unlist(p$force_include), min_tss_dist = as.numeric(p$min_tss_dist_bp),
                 tf_target_mode = as.character(p$tf_target_mode), exclude_targets = as.character(unlist(p$exclude_targets)))

# ---- Skin's diagnostics (:159-185) ------------------------------------------------------------------------------------
F <- r$features; P <- r$pairs
cleo_log_count("FEATURES (TF / HVG / Enhancer / total; budget)", n = sprintf("%d / %d / %d / %d; %d",
               sum(F$type == "TF"), sum(F$type == "HVG"), sum(F$type == "Enhancer"), nrow(F), as.integer(p$max_features)))
cleo_log_count("selected enhancer-gene pairs", n = nrow(P))
q <- function(x) paste(sprintf("%.3g", stats::quantile(x, c(0, .25, .5, .75, 1))), collapse = " / ")
cat(sprintf("INFO   selected enhancer scores (min / 25%% / median / 75%% / max): %s\n", q(P$peak_score)))
cat(sprintf("INFO   enhancer-TSS distances in bp (min / 25%% / median / 75%% / max): %s\n", q(P$dist)))
ept <- P[, .N, by = gene]$N
cat(sprintf("INFO   enhancers per target (min / median / max): %d / %g / %d | enhancers shared by > 1 target: %d\n",
            min(ept), stats::median(ept), max(ept), sum(F[type == "Enhancer"]$n_targets > 1)))
cat(sprintf("INFO   prior support among the selected pairs: PCHi-C high %d | PCHi-C intermediate %d | TSS±25kb %d | GeneHancer %d (counts only)\n",
            sum(P$pchic_high), sum(P$pchic_int), sum(P$tss25), sum(P$genehancer)))
nodes <- F$feature
pin <- unique(pn[node_1 %in% nodes & node_2 %in% nodes & node_1 != node_2])
cat("INFO   prior rows among the selected features per method:", if (nrow(pin)) paste(names(table(pin$method)), table(pin$method), collapse = " | ") else "none", "\n")
cat(sprintf("INFO   forced genes: %s (admitted first as targets: %s; without enhancers: %s)\n",
            if (length(unlist(p$force_include))) paste(unlist(p$force_include), collapse = ", ") else "none",
            if (length(r$forced_targets)) paste(r$forced_targets, collapse = ", ") else "none",
            if (length(r$forced_only)) paste(r$forced_only, collapse = ", ") else "none"))
cat("FEATURE LIST (order = matrix column order):\n")
for (ty in c("TF", "HVG", "Enhancer")) cat(sprintf("  %s (%d): %s\n", ty, sum(F$type == ty), paste(F[type == ty]$feature, collapse = ", ")))

fwrite(F, sm@output$features, sep = "\t", na = "NA")
fwrite(P, sm@output$pairs, sep = "\t")
fwrite(r$candidates, sm@output$candidates, sep = "\t")
cleo_log_done(sm)
