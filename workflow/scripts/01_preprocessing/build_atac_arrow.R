# Rule prep_build_atac_arrow (ATAC port).
#
# One sample: Cell Ranger ARC fragments -> ArchR Arrow file (TileMatrix + GeneScoreMatrix) -> ArchR doublet scores
# -> ArchR doublet CALLS. Port of GenerateArrows.R (byte-identical in T2D / V2 / Skin; T2D = reference for
# preprocessing). Line numbers "[old :N]" refer to T2D/workflow/scripts/preprocessing/scATAC/GenerateArrows.R.
#
# What changes vs old:
#   * validBarcodes = RNA QC part-1 cells, BEFORE SOLO                  [old: none, :55-63]
#   * minTSS 4 / minFrags 1000 from the config (rows 16, 17)                          [old: 1.2 / 1000 hard-coded :59-60]
#   * maxFrags made explicit (her rule "every threshold in config"); default 1e5 = the ArchR default the old code
#     used without saying so (ArchR 1.0.3 createArrowFiles formals)
#   * seed 42 from the config. NOTE: ArchR's doublet simulation re-seeds itself with set.seed(1)
#     inside .addDoubScores (ArchR 1.0.3 source); that internal seed cannot be changed without patching ArchR.
#   * threads from the config (default 4 = old hard-coded value :50)
#   * the doublet CALLS are written to a table instead of only subsetting a saved project [old :82-106]; the
#     calls are made by ArchR's own filterDoublets with its defaults (old :100). The per-sample project is NOT kept
#     (the old init_arrow copy was only an intermediate; the global project is built later).
#   * extra ATAC QC metrics (nucleosome ratio, blacklist ratio, promoter ratio) are REPORTED, not filtered.
#   * NEW: Cleo counts the fragments of every RNA valid barcode itself, in
#     one streaming pass over the fragments file (gzip | awk, valid barcodes only, constant memory). Reason: ArchR drops
#     barcodes outside minFrags..maxFrags BEFORE it writes its Pre-Filter metadata (ArchR 1.0.3 .tmpToArrow: bcPass),
#     so ArchR alone cannot say whether a missing barcode had no fragments or failed the fragment range. The same pass
#     gives the chrM fragment fraction per barcode (report only): ArchR never reads chrM, because its hg38 chromSizes
#     hold chr1-22, chrX, chrY only (getChromSizes(); createArrowFiles' excludeChr = chrM, chrY applies to the tile and
#     gene-score matrices). Cleo's count on ArchR's own chromosomes is checked against ArchR's nFrags (CHECK line;
#     Cleo >= nFrags expected; an unexplained range failure stops with E901). A fragments file with no
#     chrM/MT lines at all gives warning W222 and chrM_fraction NA, not 0 (minimal fix).
#   * NEW: chromosome names "chr1".."chrY" / "chrM" AND Ensembl-style "1".."Y" / "MT" are
#     both counted (the T2D Cell Ranger files use the second style and a 6th column; ArchR reads both, see
#     atac_helpers.R cleo_fragment_chrom_names). Cleo < nFrags is REPORTED (cells and largest gap), not a stop (5
#     monocyte cells, 1-5 fragments). Cleo = 0 on ArchR's chromosomes for every cell while ArchR read fragments stops
#     with E223 (Cleo cannot read the chromosome names).
#   * ArchR not scoring doublets (all scores -1): warning W223, scores NA,
#     column archr_doublets_scored, SOLO-only doublets for that sample; partial -1 stops with E222.
#   * genome from config.organism (no hard-coded hg38); the schema allows hg38 only.

log_path <- snakemake@log[[1]]
dir.create(dirname(log_path), recursive = TRUE, showWarnings = FALSE)
con <- file(log_path, open = "wt")
sink(con, split = TRUE)                                                  # [old :4-11]
sink(con, type = "message")
on.exit({ try(sink(type = "message"), silent = TRUE); try(sink(), silent = TRUE); try(close(con), silent = TRUE) }, add = TRUE)

common <- file.path(snakemake@scriptdir, "..", "common")
source(file.path(common, "cleo_errors.R"))
source(file.path(common, "cleo_log.R"))
source(file.path(common, "atac_helpers.R"))
cleo_log_start(snakemake)

p <- snakemake@params
seed <- as.integer(p[["seed"]]); set.seed(seed)
sample <- snakemake@wildcards[["sample"]]
fragments <- normalizePath(snakemake@input[["fragments"]], mustWork = TRUE)
arrow_out <- cleo_abs(snakemake@output[["arrow"]])
outdir <- dirname(arrow_out)
qc_dir <- cleo_abs(snakemake@output[["qc_dir"]])
qc_table_out <- cleo_abs(snakemake@output[["qc_table"]])   # absolute: we setwd() below
valid_path <- normalizePath(snakemake@input[["valid_barcodes"]], mustWork = TRUE)

# fragments + index: same hard checks as old [:33-35] (the input check rule, E103, already covers the .tbi)
if (!file.exists(paste0(fragments, ".tbi"))) cleo_fail("E103", paste0(fragments, ".tbi"))

valid <- readLines(valid_path)
valid <- valid[nzchar(valid)]
if (length(valid) == 0) cleo_fail("E202", sprintf("%s: the RNA valid-barcodes file is empty", sample))
if (anyDuplicated(valid)) cleo_fail("E205", sprintf("%s: duplicated barcodes in %s", sample, snakemake@input[["valid_barcodes"]]))
cleo_log_count("RNA valid barcodes (QC part 1, before SOLO)", n = length(valid))

suppressPackageStartupMessages({ library(ArchR) })
genome <- p[["genome"]]
if (!identical(genome, "hg38")) cleo_fail("E901", paste("only hg38 is supported in v0.1.0; got", genome))
suppressPackageStartupMessages(library(BSgenome.Hsapiens.UCSC.hg38))   # [old :43]
addArchRGenome(genome)                                                   # [old :47]
addArchRThreads(as.integer(p[["threads"]]))                              # [old :50: 4]

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
setwd(outdir)                                                            # [old :37] ArchRLogs/ is written here
cat("Working directory:", getwd(), "\n")

# ── Fragments per RNA valid barcode, counted by Cleo (also gives the chrM fraction) ──────────────────
# Columns: barcode, all fragments in the file, chrM/MT fragments, fragments on the chromosomes ArchR reads (chr1-22, X,
# Y, also spelled 1-22, X, Y). One fragment = one line of the fragments file, as ArchR counts them (.tmpToArrow).
mito_names <- paste(CLEO_MITO_CHROMS, collapse = "/")
archr_chroms <- as.character(GenomicRanges::seqnames(getChromSizes()))
counts_tmp <- file.path(outdir, paste0(sample, ".fragment_counts.tmp.tsv"))
t_count <- Sys.time()
fc <- cleo_count_fragments(fragments, valid_path, archr_chroms, counts_tmp)
if (is.null(fc)) cleo_fail("E102", sprintf("%s: could not read %s (gzip | awk failed)", sample, fragments))
cat(sprintf("Fragments counted per valid barcode in %.1f s\n", as.numeric(difftime(Sys.time(), t_count, units = "secs"))))
# E104 early, before ArchR runs (~45 min per sample): no RNA barcode has a single fragment = wrong files or barcodes
if (!any(valid %in% fc$barcode)) {
  first_frag <- system2("bash", c("-c", shQuote(sprintf("gzip -dc %s | grep -v '^#' | head -n 1 | cut -f 4", shQuote(fragments)))),
                        stdout = TRUE)
  cleo_fail("E104", sprintf("%s: none of the %d RNA barcodes occur in the fragments file (first RNA barcode: %s; first fragments barcode: %s)",
                            sample, length(valid), valid[1], if (length(first_frag)) first_frag[1] else "none"))
}

# ── Arrow file ────────────────────────────────────────────────────────────────────────────────────────────────
arrow <- createArrowFiles(                                               # [old :55-63]
  inputFiles     = setNames(fragments, sample),
  sampleNames    = sample,
  outputNames    = sub("\\.arrow$", "", arrow_out),
  validBarcodes  = setNames(list(valid), sample),                        # RNA QC part-1 cells
  minTSS         = as.numeric(p[["min_tss"]]),                           # old runs: 1.2
  minFrags       = as.integer(p[["min_frags"]]),
  maxFrags       = as.integer(p[["max_frags"]]),                         # ArchR default, made explicit
  addTileMat     = TRUE,                                                 # [old :61]
  addGeneScoreMat = TRUE,                                                # [old :62]
  QCDir          = qc_dir
)
if (!identical(normalizePath(arrow), arrow_out)) cleo_fail("E901", paste("ArchR wrote", arrow, "not", arrow_out))

# ── Doublet scores (in the Arrow file) ────────────────────────────────────────────────────────────────────────
addDoubletScores(                                                        # [old :71-76]
  input     = arrow,
  k         = as.integer(p[["doublet_k"]]),                              # old 10
  knnMethod = p[["doublet_knn_method"]],                                 # old "UMAP"
  LSIMethod = as.integer(p[["doublet_lsi_method"]]),                     # old 1
  outDir    = qc_dir
)

# ── Doublet calls: ArchR's own filterDoublets on a throw-away per-sample project ──────────────────────────────
tmp_proj <- file.path(outdir, "tmp_doublet_project")
proj <- ArchRProject(ArrowFiles = arrow, outputDirectory = tmp_proj, copyArrows = FALSE, showLogo = FALSE)
cc <- as.data.frame(getCellColData(proj))
proj_f <- filterDoublets(proj, filterRatio = as.numeric(p[["doublet_filter_ratio"]]),   # [old :100], ArchR defaults
                         cutEnrich = as.numeric(p[["doublet_cut_enrich"]]))
removed <- setdiff(rownames(cc), rownames(getCellColData(proj_f)))
# ── ArchR may REFUSE to score doublets (Cleo keeps ArchR's default force = FALSE, as
# the old runs). ArchR 1.0.3 .simulateProjectDoublets: if the mean correlation r between the cells' UMAP and their
# re-projected UMAP is < 0.9 (ArchR logs "UMAP Projection R^2" = r^2), it writes -1 for every DoubletScore /
# DoubletEnrichment, with the message quoted in W223 (monocytes 5 of 7 samples, T2D 7 of 19).
# Then: warning W223, scores written as NA (not -1), archr_doublets_scored = FALSE, no ArchR doublets: doublets for this
# sample come from SOLO only. -1 is never a real score (scores and enrichments are >= 0), so a MIX stops (E222).
neg <- cc$DoubletScore == -1 | cc$DoubletEnrichment == -1
archr_scored <- !all(neg)
if (any(neg) && !all(neg))
  cleo_fail("E222", sprintf("%s: %d of %d cells have DoubletScore/DoubletEnrichment -1 and the others real scores", sample, sum(neg), length(neg)))
archr_r <- NA_real_
if (!archr_scored) {
  ds <- list.files(qc_dir, pattern = "-Doublet-Summary\\.rds$", recursive = TRUE, full.names = TRUE)
  if (length(ds)) archr_r <- tryCatch(mean(readRDS(ds[1])$doubletResults$projectionCorrelation$UMAP), error = function(e) NA_real_)
  if (length(removed)) cleo_fail("E901", sprintf("%s: ArchR refused doublet scoring but filterDoublets removed %d cells", sample, length(removed)))
  r_txt <- if (is.na(archr_r)) "r below 0.9" else sprintf("r = %.3f < 0.9", archr_r)
  archr_refusal_msg <- sprintf(paste0("%s: ArchR did not score doublets (UMAP re-projection correlation %s). ArchR's message: ",
                                      "\"Correlation of UMAP Projection is below 0.9 (normally this is ~0.99). This means there is ",
                                      "little heterogeneity in your sample and thus doubletCalling is inaccurate.\" ",
                                      "Doublets for this sample come from SOLO only."), sample, r_txt)
  cleo_warn("W223", archr_refusal_msg)
}
unlink(tmp_proj, recursive = TRUE)

# ── Per-barcode QC table: every RNA valid barcode, whether it reached the Arrow, why not, and ArchR's metrics ──
pre <- as.data.frame(readRDS(file.path(qc_dir, sample, paste0(sample, "-Pre-Filter-Metadata.rds"))))
pre$barcode <- cleo_strip_cell_names(sample, pre$cellNames)
tab <- data.frame(barcode = valid, stringsAsFactors = FALSE)
f <- match(tab$barcode, fc$barcode)
tab$frags_in_file <- ifelse(is.na(f), 0, fc$frags_in_file[f])           # Cleo's count, all chromosomes
tab$frags_chrM <- ifelse(is.na(f), 0, fc$frags_chrM[f])
tab$chrM_fraction <- ifelse(tab$frags_in_file > 0, tab$frags_chrM / tab$frags_in_file, NA)   # report only
no_chrM <- sum(tab$frags_chrM) == 0   # (parked; minimal fix): a fragments file can hold NO chrM/MT lines at all
if (no_chrM) {                        # (found on a monocyte sample): then the fraction is unknown, not 0
  tab$chrM_fraction <- NA_real_
  cleo_warn("W222", sprintf("%s: no chrM/MT fragments found in the fragments file (%s); chrM fraction reported as NA",
                            sample, basename(fragments)))
}
tab$frags_archr_chroms <- ifelse(is.na(f), 0, fc$frags_archr_chroms[f]) # Cleo's count on ArchR's chromosomes
tab$in_fragments <- tab$frags_in_file > 0                               # at least one fragment in the file
tab$in_arrow_prefilter <- tab$barcode %in% pre$barcode                  # passed ArchR's fragment range (min/max)
tab$fails_fragment_range <- tab$in_fragments & !tab$in_arrow_prefilter  # ArchR dropped it before Pre-Filter
tab$below_min_frags <- tab$fails_fragment_range & tab$frags_archr_chroms < as.integer(p[["min_frags"]])
tab$above_max_frags <- tab$fails_fragment_range & tab$frags_archr_chroms > as.integer(p[["max_frags"]])
m <- match(tab$barcode, pre$barcode)
tab$nFrags <- pre$nFrags[m]                                             # ArchR's count (NA if not in Pre-Filter)
tab$TSSEnrichment <- pre$TSSEnrichment[m]
tab$pass_tss <- !is.na(tab$TSSEnrichment) & tab$TSSEnrichment >= as.numeric(p[["min_tss"]])
cc$barcode <- cleo_strip_cell_names(sample, rownames(cc))
tab$atac_qc_pass <- tab$barcode %in% cc$barcode                          # = in the Arrow file
k <- match(tab$barcode, cc$barcode)
for (col in c("NucleosomeRatio", "BlacklistRatio", "PromoterRatio", "nMonoFrags", "nDiFrags", "nMultiFrags",
              "DoubletScore", "DoubletEnrichment")) tab[[col]] <- cc[[col]][k]   # report only
tab$archr_doublets_scored <- archr_scored                               # per sample, same on every row (W223)
if (!archr_scored) { tab$DoubletScore <- NA_real_; tab$DoubletEnrichment <- NA_real_ }   # NA, never ArchR's -1
tab$archr_doublet <- tab$atac_qc_pass & cleo_archr_cell_names(sample, tab$barcode) %in% removed

# ── Hard checks (fail with a code, never a silent fallback) ──────────────────────────────────────────────────
if (!any(tab$atac_qc_pass))
  cleo_fail("E202", sprintf("%s: 0 cells pass ATAC QC (TSS >= %s, %d <= fragments <= %d)", sample,
                            p[["min_tss"]], as.integer(p[["min_frags"]]), as.integer(p[["max_frags"]])))
if (sum(tab$atac_qc_pass) != nrow(cc)) cleo_fail("E901", "Arrow cells are not all RNA valid barcodes")

n_in <- sum(tab$atac_qc_pass)
cleo_log_count("RNA valid barcodes found in the fragments file", before = nrow(tab), after = sum(tab$in_fragments))
cleo_log_count(sprintf("  failing the fragment range (ArchR: %d <= fragments <= %d)", as.integer(p[["min_frags"]]), as.integer(p[["max_frags"]])),
               n = sprintf("%d (below min %d, above max %d; Cleo's count)", sum(tab$fails_fragment_range),
                           sum(tab$below_min_frags), sum(tab$above_max_frags)))
cleo_log_count("in ArchR's Pre-Filter metadata (fragment range passed)", n = sum(tab$in_arrow_prefilter))
cleo_log_count("  failing min TSS enrichment", n = sum(tab$in_arrow_prefilter & !tab$pass_tss))
cleo_log_count("cells passing ATAC QC (in the Arrow file)", before = sum(tab$in_fragments), after = n_in)
# Review and. Cleo counts EVERY fragment line on the chromosomes ArchR reads; that is
# also what ArchR's fragment range (min/max) uses (.tmpToArrow bcPass). ArchR's nFrags is counted later from the Arrow
# file, AFTER ArchR drops fragments shorter than 10 bp or longer than 2000 bp (minFragSize / maxFragSize), so Cleo >=
# nFrags is expected. Cleo < nFrags is REPORTED here, not a stop: the real monocyte tables have 5 cells in 3 of
# 7 samples 1-5 fragments below ArchR (cause UNVERIFIED). Cleo = 0 for every cell while ArchR read fragments means
# Cleo cannot read the file's chromosome names (older tables): stop, E223.
pf <- tab$in_arrow_prefilter
chk <- cleo_fragment_count_check(tab$frags_archr_chroms[pf], tab$nFrags[pf])
cat(sprintf(paste0("CHECK  fragments per Pre-Filter cell, Cleo's count (all fragments on the %d chromosomes ArchR reads, no %s) vs ",
                   "ArchR nFrags (excludes fragments < 10 bp or > 2000 bp, so Cleo >= nFrags is expected): equal for %d, ",
                   "Cleo larger for %d (fragments outside 10-2000 bp), Cleo smaller for %d (largest gap %d fragments%s), of %d cells\n"),
            length(archr_chroms), mito_names, chk$n_eq, chk$n_gt, chk$n_lt, as.integer(chk$max_gap),
            if (chk$n_lt > 0) paste0("; e.g. ", tab$barcode[pf][chk$first_lt]) else "", chk$n))
if (chk$all_zero) {
  first_chr <- system2("bash", c("-c", shQuote(sprintf("gzip -dc %s | grep -v '^#' | head -n 1 | cut -f 1", shQuote(fragments)))),
                       stdout = TRUE)
  cleo_fail("E223", sprintf(paste0("%s: Cleo counted 0 fragments on ArchR's chromosomes for all %d cells ArchR read (ArchR nFrags > 0): ",
                                   "chromosome-name mismatch. Cleo accepts %s (or %s) and mito %s; the first chromosome name in %s is '%s'"),
                            sample, chk$n, paste(archr_chroms[c(1, length(archr_chroms))], collapse = ".."),
                            paste(gsub("chr", "", archr_chroms[c(1, length(archr_chroms))], fixed = TRUE), collapse = ".."),
                            mito_names, basename(fragments), if (length(first_chr)) first_chr[1] else "none"))
}
unexplained <- tab$fails_fragment_range & !tab$below_min_frags & !tab$above_max_frags
if (any(unexplained))
  cleo_fail("E901", sprintf("%s: %d barcodes failed ArchR's fragment range although Cleo's count is inside %d-%d (e.g. %s)",
                            sample, sum(unexplained), as.integer(p[["min_frags"]]), as.integer(p[["max_frags"]]),
                            tab$barcode[which(unexplained)[1]]))
if (archr_scored) {
  cleo_log_count(sprintf("ArchR doublets (filterDoublets; removes up to n^2/1e5 = %d of %d)", cleo_archr_doublet_cap(n_in, as.numeric(p[["doublet_filter_ratio"]])), n_in),
                 n = sum(tab$archr_doublet))
} else {
  cleo_log_count("ArchR doublets", n = "not scored (ArchR refused; W223): SOLO only for this sample")
  cat("REPORT", archr_refusal_msg, "\n")
}
cat(sprintf("REPORT %s: median TSS enrichment %.2f | median fragments %.0f | median nucleosome ratio %.3f | median blacklist ratio %.4f (no filter on the last two, D4)\n",
            sample, median(tab$TSSEnrichment[tab$atac_qc_pass]), median(tab$nFrags[tab$atac_qc_pass]),
            median(tab$NucleosomeRatio[tab$atac_qc_pass]), median(tab$BlacklistRatio[tab$atac_qc_pass])))
q_m <- function(x) { x <- x[!is.na(x)]; if (!length(x)) return("none")
  q <- quantile(x, c(0.25, 0.5, 0.75)); sprintf("median %.4f (IQR %.4f-%.4f, n = %d)", q[2], q[1], q[3], length(x)) }
if (no_chrM) {
  cat(sprintf("REPORT %s chrM fragment fraction: NOT MEASURABLE (no chrM/MT fragments found in the fragments file; W222; written as NA)\n", sample))
} else {
  cat(sprintf("REPORT %s chrM fragment fraction (report only; ArchR never reads chrM): valid barcodes in the fragments file: %s | cells passing ATAC QC: %s\n",
              sample, q_m(tab$chrM_fraction[tab$in_fragments]), q_m(tab$chrM_fraction[tab$atac_qc_pass])))
}

write.table(tab, qc_table_out, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
cat("\nR session:\n"); print(sessionInfo())
cleo_log_done(snakemake)
