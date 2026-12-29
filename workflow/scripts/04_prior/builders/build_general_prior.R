# Builds a GENERAL (tissue-level, data-independent) prior network file for module 04.
# NOT a pipeline rule in v0.1.0: run once per tissue, put the parquet on Zenodo / into resources.cache_dir
# (resources/manifest.yaml: general_prior_<tissue>), then prior_build_network maps it onto each run's peaks.
#
#   Rscript workflow/scripts/04_prior/builders/build_general_prior.R <settings.yaml>
#
# Port of the fixed Skin prior builder (build_skin_prior_Sept2026.R + genehancer_skin_prior_Sept2026.R), with the tissue as a setting. Layers (each one
# optional: leave it out / null to build without it; method labels exactly as Skin's):
#   pchic_high          "PCHi-C_high_confidence"          region -> bait gene, distinct, "." / NA genes dropped (:85-94)
#   pchic_intermediate  "PCHi-C_intermediate_confidence"  the same, minus pairs already in the high tier (:92-95)
#   chip_atlas          "ChIP-Atlas"                      TF -> region; region IDs rewritten as plain integers (:30-57)
#   genehancer          "Genehancer"                      region -> gene; ALL connected genes of each element (the GFF
#                       is parsed by hand: rtracklayer::import() keeps only one value of a repeated attribute, the LAST
#                       connected gene); elements active in the tissue, type Enhancer, symbol genes,
#                       association score >= min_assoc_score (genehancer_..._Sept2026.R:23-26, 29-78).
#                       LICENCE: GeneHancer (LifeMap academic terms of 28 Apr 2026) may not be redistributed
#                       or incorporated into a pipeline/tool, nor used to operate a statistical-learning system, without
#                       LifeMap's written consent. So this layer is OFF unless the user configures it with a file THEY
#                       obtained under their own licence; Cleo never downloads, bundles or ships GeneHancer data, and the
#                       builder prints only counts for it (never rows). A shipped prior must be built without it.
#   tss                 "TSS±25kb"                        strand-aware RefSeq transcript TSS +/- 25 kb (:59-81). OFF by
#                       default for new tissues: now the pipeline builds it itself (rule prior_tss_links) and
#                       drops a general prior's own TSS rows. Kept here only to rebuild the Skin Sept 2026 file.
# Checks before saving (builder :23-28, 108-112): every region ID "chr-start-end" with plain integers, every row links
# exactly one region to one gene/TF, no duplicated (node_1, node_2, method), no "AS1" gene (the old hyphen split).
# Writes <output> (parquet, zstd 6, columns node_1, node_2, method) and <output>.summary.tsv (rows per layer + input md5s).
#
# settings.yaml (paths relative to the folder you run from); every layer block may be omitted:
#   tissue: skin
#   output: General_skin_PN.parquet
#   layers:
#     pchic_high:         {file: High_confidence_pchic_ready.rds, region_column: otherEnd_id, gene_column: bait_gene}
#     pchic_intermediate: {file: medium_confidence_pchic_ready.rds, region_column: otherEnd_id, gene_column: bait_gene}
#     chip_atlas:         {file: chip_ready.rds, tf_column: 1, region_column: 2}
#     genehancer:         # EITHER the GFF + tissues file ...
#       gff: GeneHancer_v5.24.gff
#       tissues_file: GeneHancer_Tissues_v5.24.txt
#       tissue_names: ["keratinocyte", "Keratinocyte (epidermal epithelial cell)", "NHEK"]
#       element_types: [Enhancer]
#       drop_genes_regex: "^ENSG|^HSALNG|^piR|^MIR|^LOC|^lnc-"
#       min_assoc_score: 1
#       links_out: skin_genehancer_links_with_scores.rds      # optional: all tissue links with scores (ablations)
#     # ... OR an already filtered links table (GHid, chr, start, end, gene, assoc_score; e.g. that links_out file):
#     #  genehancer: {links_table: skin_genehancer_links_with_scores.rds, min_assoc_score: 1}
#     tss: {gtf: hg38.ncbiRefSeq.gtf.gz}                        # only to rebuild the Skin Sept 2026 file
# Input tables: .rds (data.frame), .parquet, or text (tab/comma, header). Columns by name or by number.

suppressPackageStartupMessages({ library(data.table); library(GenomicRanges); library(yaml) })
a <- commandArgs(TRUE); if (length(a) != 1) stop("usage: Rscript build_general_prior.R <settings.yaml>")
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
cleo_c_rank <- function(x) match(x, sort(unique(x), method = "radix"))
cleo_fail <- function(code, detail = "") stop(sprintf("[CLEO-%s] %s", code, detail), call. = FALSE)
source(file.path(here, "..", "prior_lib.R"))      # REGION_RE, TSS_LABEL, cleo_read_refseq_transcripts, cleo_tss_windows
set.seed(42)
`%||%` <- function(x, y) if (is.null(x)) y else x
cfg <- yaml::read_yaml(a[1]); L <- cfg$layers
if (is.null(cfg$tissue) || is.null(cfg$output)) stop("settings need 'tissue' and 'output'")
cat(sprintf("== Cleo general prior builder | tissue %s | output %s ==\n", cfg$tissue, cfg$output))
md5s <- list()
note_in <- function(f) { md5s[[f]] <<- unname(tools::md5sum(f)); cat(sprintf("input %s  md5 %s\n", f, md5s[[f]])) }

read_any <- function(f) {
  note_in(f)
  if (grepl("\\.rds$", f, ignore.case = TRUE)) return(as.data.frame(readRDS(f)))
  if (grepl("\\.parquet$", f, ignore.case = TRUE)) return(as.data.frame(arrow::read_parquet(f)))
  as.data.frame(utils::read.delim(f, sep = if (grepl("\\.csv(\\.gz)?$", f)) "," else "\t", colClasses = "character",
                                  na.strings = character(0), check.names = FALSE, quote = ""))
}
col <- function(d, k) { v <- if (is.numeric(k)) d[[k]] else d[[as.character(k)]]; if (is.null(v)) stop("column ", k, " not found"); as.character(v) }
check_ids <- function(ids, what) {                                       # builder :23-28
  ok <- grepl(REGION_RE, ids)
  if (!all(ok)) stop(what, ": ", sum(!ok), " malformed region IDs", if (cleo_is_genehancer(what)) " (GeneHancer: not shown, licence)" else paste0(", e.g. ", paste(head(ids[!ok], 5), collapse = ", ")))
}
normalise_ids <- function(ids) {                                         # builder :30-34
  p <- do.call(rbind, strsplit(ids, "-", fixed = TRUE))
  sprintf("%s-%d-%d", p[, 1], as.integer(round(as.numeric(p[, 2]))), as.integer(round(as.numeric(p[, 3]))))
}
layers <- list()

# ── GeneHancer: ALL connected genes per element (cleo_genehancer_links_from_gff in prior_lib.R) ─────────────────
if (!is.null(L$genehancer)) {
  g <- L$genehancer; min_s <- if (is.null(g$min_assoc_score)) 1 else as.numeric(g$min_assoc_score)
  if (!is.null(g$links_table)) {
    links <- as.data.table(read_any(g$links_table))
    for (k in c("GHid", "chr", "start", "end", "gene", "assoc_score")) if (!k %in% names(links)) stop("genehancer links_table needs column ", k)
    links[, assoc_score := as.numeric(assoc_score)]
    cat(sprintf("GeneHancer links table: %d links (already filtered for tissue / type / genes)\n", nrow(links)))
  } else {
    note_in(g$gff); long <- cleo_genehancer_links_from_gff(g$gff)
    ti <- data.table::fread(g$tissues_file, sep = "\t", quote = "", fill = TRUE); note_in(g$tissues_file)
    if (!all(c("GHid", "tissue") %in% names(ti))) stop("GeneHancer tissues file needs columns GHid, tissue")
    ids <- unique(ti[tissue %in% unlist(g$tissue_names), GHid])
    types <- if (is.null(g$element_types)) "Enhancer" else unlist(g$element_types)
    drop <- if (is.null(g$drop_genes_regex)) "^ENSG|^HSALNG|^piR|^MIR|^LOC|^lnc-" else g$drop_genes_regex
    cat(sprintf("GeneHancer elements active in %s: %d\n", paste(unlist(g$tissue_names), collapse = " / "), length(ids)))
    links <- long[GHid %in% ids & type %in% types & !grepl(drop, gene)]
    cat(sprintf("GeneHancer tissue %s-element links (all scores): %d\n", paste(types, collapse = "/"), nrow(links)))
    if (!is.null(g$links_out)) { saveRDS(as.data.frame(links[, .(GHid, chr, start, end, gene, assoc_score)]), g$links_out); cat("saved", g$links_out, "\n") }
  }
  links <- links[assoc_score >= min_s]
  cat(sprintf("GeneHancer score >= %g: %d links | %d enhancers | %d genes\n", min_s, nrow(links), uniqueN(links$GHid), uniqueN(links$gene)))
  gh <- unique(data.table(node_1 = sprintf("%s-%d-%d", links$chr, as.integer(links$start), as.integer(links$end)), node_2 = links$gene))
  if (any(gh$node_2 == "AS1")) stop("GeneHancer: gene 'AS1' found (hyphenated names were split)")
  layers$Genehancer <- gh[, method := "Genehancer"]
}

# ── ChIP-Atlas (TF -> region) ───────────────────────────────────────────────────────────────────────────────────
if (!is.null(L$chip_atlas)) {
  d <- read_any(L$chip_atlas$file)
  ch <- data.table(node_1 = col(d, L$chip_atlas$tf_column %||% 1), node_2 = col(d, L$chip_atlas$region_column %||% 2))
  n_sci <- sum(grepl("e\\+", ch$node_2)); ch[, node_2 := normalise_ids(node_2)]
  cat(sprintf("ChIP-Atlas: %d region IDs rewritten from scientific notation\n", n_sci))
  layers$`ChIP-Atlas` <- unique(ch)[, method := "ChIP-Atlas"]
}

# ── PCHi-C tiers (region -> bait gene), mutually exclusive ──────────────────────────────────────────────────────
pchic <- function(s) { d <- read_any(s$file)
  x <- unique(data.table(node_1 = col(d, s$region_column %||% "otherEnd_id"), node_2 = col(d, s$gene_column %||% "bait_gene")))
  x[!is.na(node_2) & node_2 != "." & node_2 != ""] }
if (!is.null(L$pchic_high)) layers$`PCHi-C_high_confidence` <- pchic(L$pchic_high)[, method := "PCHi-C_high_confidence"]
if (!is.null(L$pchic_intermediate)) {
  med <- pchic(L$pchic_intermediate)
  if (!is.null(layers$`PCHi-C_high_confidence`)) {
    hi <- layers$`PCHi-C_high_confidence`[, .(node_1, node_2)]
    n_both <- nrow(fintersect(med, hi)); med <- fsetdiff(med, hi)
    cat(sprintf("PCHi-C intermediate: %d pairs already in the high tier removed\n", n_both))
  }
  layers$`PCHi-C_intermediate_confidence` <- med[, method := "PCHi-C_intermediate_confidence"]
}

# ── TSS ± 25 kb (only to rebuild the Skin Sept 2026 file; the pipeline builds this layer itself) ──────────────────
if (!is.null(L$tss)) {
  note_in(L$tss$gtf)
  w <- cleo_tss_windows(cleo_read_refseq_transcripts(L$tss$gtf), 25000)
  layers[[TSS_LABEL]] <- unique(data.table(node_1 = sprintf("%s-%d-%d", w$chr, as.integer(w$start), as.integer(w$end)), node_2 = w$gene))[, method := TSS_LABEL]
  cat(sprintf("TSS±25kb: window width median %g\n", median(w$end - w$start + 1)))
} else cat("TSS±25kb: not built (the pipeline's prior_tss_links builds this layer)\n")

if (!length(layers)) stop("no layer configured")
for (m in names(layers)) {
  x <- layers[[m]]; reg <- if (m == "ChIP-Atlas") x$node_2 else x$node_1
  check_ids(reg, m)
  cat(sprintf("layer %-32s rows %9d | regions %8d | genes/TFs %6d\n", m, nrow(x), uniqueN(reg), uniqueN(if (m == "ChIP-Atlas") x$node_1 else x$node_2)))
}
PN <- rbindlist(layers, use.names = TRUE)
r1 <- grepl(REGION_RE, PN$node_1); r2 <- grepl(REGION_RE, PN$node_2)
if (!all(xor(r1, r2))) stop("rows that do not link exactly one region to one gene/TF: ", sum(!xor(r1, r2)))
if (anyDuplicated(PN[, .(node_1, node_2, method)])) stop("duplicated rows within a method")
dir.create(dirname(cfg$output), recursive = TRUE, showWarnings = FALSE)
arrow::write_parquet(as.data.frame(PN), cfg$output, compression = "zstd", compression_level = 6)
sm <- PN[, .N, by = method]
fwrite(rbind(data.table(item = paste0("rows:", sm$method), value = as.character(sm$N)),
             data.table(item = c("tissue", "output_md5", paste0("input_md5:", names(md5s))),
                        value = c(cfg$tissue, unname(tools::md5sum(cfg$output)), unlist(md5s)))),
       paste0(cfg$output, ".summary.tsv"), sep = "\t")
cat(sprintf("saved %s (%d rows, md5 %s) + .summary.tsv\n", cfg$output, nrow(PN), unname(tools::md5sum(cfg$output))))
