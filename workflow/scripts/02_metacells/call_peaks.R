# Rule mc_call_peaks (ATAC port).
#
# ONE global ArchR project over all samples -> keep the cells that are used -> label them with
# their metacell and metacell Leiden cluster -> pseudobulk coverages + MACS2 per group (group = sample x
# seacells_leiden) -> ONE fixed-width (501 bp), iteratively merged peak set (addReproduciblePeakSet; no reduce(),
# rows 19/20) -> PeakMatrix with ceiling 4 for every cell.
# With peaks.source = user, the user's BED replaces steps "coverages + MACS2" (old Skin path:
# GenerateReferencePeakMat_fromGRETA.R + UpdateReferenceMatrix.R:56-65).
#
# Ported from (T2D = reference for ArchR steps, E1; Skin for the metacelling part):
#   AddMetadata.R   (T2D :44-110)  barcode map -> SEACell + seacells_leiden on the ArchR cells; drop cells without a metacell
#   callPeaks.R     (T2D :39-110)  addGroupCoverages + addReproduciblePeakSet(groupBy = "seacells_leiden"), ArchR defaults
#   UpdateReferenceMatrix.R (T2D :56-79, Skin identical)  addPeakSet + addPeakMatrix (ArchR default ceiling = 4)
# Changes (each traced): global project + groups = sample x seacells_leiden; MACS2 from the rule's conda
# env, never a config path; ceiling explicit; every ArchR threshold from the config
# (her rule "every threshold in config"; defaults = the ArchR 1.0.3 defaults the old code used); BED written 0-based
# with rtracklayer; blacklist removal checked and reported; seed 42 (rows 26/31).
# Which cells: RNA cells that are in a metacell (cell_to_metacell.tsv = selected cells when selection is on),
# that passed ATAC QC and are not a doublet by either caller (keep_atac, design A). Same set as old AddMetadata.R:61-81
# (barcode map ∩ ArchR cells after filterDoublets) except that SOLO doublets are now excluded explicitly.
# Blacklist: ArchR 1.0.3's MACS2 branch of addReproduciblePeakSet removes peaks whose SUMMIT is
# blacklisted (.identifyReproduciblePeaks); its whole-peak subsetByOverlaps(..., blacklist, invert = TRUE) sits only in
# the TileMatrix branch (peakMethod = "tiles"), so a 501 bp peak whose edge reaches into a blacklisted region stays
# (confirmed in the ArchR source). Called peaks: every peak touching the blacklist is removed and counted.
# User BED: used as given and the overlapping peaks are counted (default); removed only with
# peaks.user_bed_remove_blacklisted: true.
# Peak names (kept as old code, agent choice): chr_start_end with the 1-based GRanges start, exactly as old
# MetacellingATACmatrices.R:75. peaks.bed and the start0 column of peaks.tsv are 0-based, so a name's start =
# BED start + 1: never build peak names from the BED; always take them from peaks.tsv.

log_path <- snakemake@log[[1]]
dir.create(dirname(log_path), recursive = TRUE, showWarnings = FALSE)
con <- file(log_path, open = "wt")
sink(con, split = TRUE); sink(con, type = "message")
on.exit({ try(sink(type = "message"), silent = TRUE); try(sink(), silent = TRUE); try(close(con), silent = TRUE) }, add = TRUE)

common <- file.path(snakemake@scriptdir, "..", "common")
source(file.path(common, "cleo_errors.R")); source(file.path(common, "cleo_log.R")); source(file.path(common, "atac_helpers.R"))
cleo_log_start(snakemake)

p <- snakemake@params
seed <- as.integer(p[["seed"]]); set.seed(seed)
samples <- as.character(unlist(p[["samples"]]))
arrows <- vapply(unlist(snakemake@input[["arrows"]]), cleo_abs, "")
cell_calls <- vapply(unlist(snakemake@input[["cell_calls"]]), cleo_abs, "")
cell_maps <- vapply(unlist(snakemake@input[["cell_maps"]]), cleo_abs, "")
selected <- if (length(unlist(snakemake@input[["selected"]]))) vapply(unlist(snakemake@input[["selected"]]), cleo_abs, "") else character(0)
proj_dir <- cleo_abs(snakemake@output[["project"]])
out <- lapply(list(bed = "peaks_bed", tsv = "peaks_tsv", groups = "groups_tsv", cells = "cells_tsv"),
              function(k) cleo_abs(snakemake@output[[k]]))
source_mode <- p[["peaks_source"]]
user_bed <- if (identical(source_mode, "user")) cleo_abs(p[["user_bed"]]) else NULL   # absolute: we setwd() below
user_bed_remove_bl <- isTRUE(as.logical(p[["user_bed_remove_blacklisted"]]))   # (default false)
stopifnot(length(arrows) == length(samples), length(cell_calls) == length(samples), length(cell_maps) == length(samples))
if (isTRUE(as.logical(p[["selection_on"]])) && length(selected) != length(samples))   # the selection must be live when it is on
  cleo_fail("E901", sprintf("cell-type selection is on but %d selected-barcode files were given for %d samples", length(selected), length(samples)))

suppressPackageStartupMessages({ library(ArchR); library(BSgenome.Hsapiens.UCSC.hg38); library(rtracklayer) })
if (!identical(p[["genome"]], "hg38")) cleo_fail("E901", paste("only hg38 is supported in v0.1.0; got", p[["genome"]]))
addArchRGenome(p[["genome"]])
addArchRThreads(as.integer(p[["threads"]]))
dir.create(dirname(proj_dir), recursive = TRUE, showWarnings = FALSE)
setwd(dirname(proj_dir))      # ArchRLogs/ (and any Rplots.pdf) go next to the outputs, not the workflow root,
cat("Working directory:", getwd(), "\n")   # as build_atac_arrow.R and the old scripts (setwd)

# ── MACS2 from the conda env of this rule: never a personal path; fail hard if absent ───────────────────
macs2 <- unname(Sys.which("macs2"))
if (identical(source_mode, "call")) {
  if (!nzchar(macs2)) cleo_fail("E805", "macs2 is not on PATH inside this rule's environment")
  cat("MACS2:", macs2, "|", system2(macs2, "--version", stdout = TRUE, stderr = TRUE), "\n")   # old callPeaks.R:55/69
}

# ── Which cells, with which labels ──────────────────────────────────────────────────────────────────────────────
keep <- list()
for (i in seq_along(samples)) {
  s <- samples[i]
  calls <- read.delim(cell_calls[i], colClasses = c(barcode = "character"))
  map <- read.delim(cell_maps[i], colClasses = "character")                # barcode, Sample_ID, SEACell, seacells_leiden
  if (!all(c("barcode", "Sample_ID", "SEACell", "seacells_leiden") %in% names(map)))
    cleo_fail("E303", sprintf("%s: cell_to_metacell table lacks columns; found %s", s, paste(names(map), collapse = ", ")))
  if (any(map$Sample_ID != s)) cleo_fail("E303", sprintf("%s: Sample_ID column holds other samples", s))
  if (anyDuplicated(map$barcode)) cleo_fail("E303", sprintf("%s: duplicated barcodes in cell_to_metacell", s))
  if (length(selected)) {                                                  # selection on -> metacell cells must be selected cells
    sel <- readLines(selected[i]); sel <- sel[nzchar(sel)]
    if (!all(map$barcode %in% sel)) cleo_fail("E303", sprintf("%s: %d metacell cells are not in the selected barcodes", s, sum(!map$barcode %in% sel)))
  }
  if (!all(map$barcode %in% calls$barcode))
    cleo_fail("E303", sprintf("%s: %d metacell cells are not RNA QC part-1 cells", s, sum(!map$barcode %in% calls$barcode)))
  k <- calls$keep_atac[match(map$barcode, calls$barcode)]
  k <- as.logical(k)
  n_match <- sum(k)
  cleo_log_count(sprintf("%s: metacell cells -> with a usable ATAC profile (ATAC QC pass, no doublet)", s), before = nrow(map), after = n_match)
  if (n_match == 0) cleo_fail("E202", sprintf("%s: no metacell cell has a usable ATAC profile (ATAC QC passed, no doublet)", s))   # E202, not E104
  m <- map[k, ]
  keep[[s]] <- data.frame(cell = cleo_archr_cell_names(s, m$barcode), Sample = s, SEACell = m$SEACell,
                          metacell_id = paste0(s, "#", m$SEACell), seacells_leiden = m$seacells_leiden,
                          peak_group = cleo_peak_group(s, m$seacells_leiden), n_rna_cells_in_sample = nrow(map),
                          stringsAsFactors = FALSE)
}
cells <- do.call(rbind, unname(keep))
if (anyDuplicated(cells$cell)) cleo_fail("E303", "duplicated cell names across samples")

# ── Global project (arrows are COPIED, so the per-sample Arrow outputs stay untouched) ───────────────────────────
proj <- ArchRProject(ArrowFiles = arrows, outputDirectory = proj_dir, copyArrows = TRUE, showLogo = FALSE)   # old GenerateArrows.R:82-86
missing <- setdiff(cells$cell, getCellNames(proj))
if (length(missing)) cleo_fail("E303", sprintf("%d kept cells are not in the Arrow files, e.g. %s", length(missing), missing[1]))
cleo_log_count("cells in the global project (all Arrow cells -> kept cells)", before = length(getCellNames(proj)), after = nrow(cells))
proj <- proj[cells$cell, ]                                                  # subset cells (old AddMetadata.R:79-81 used subsetCells)
for (col in c("SEACell", "metacell_id", "seacells_leiden", "peak_group"))      # old AddMetadata.R:70-90
  proj <- addCellColData(proj, data = cells[[col]], cells = cells$cell, name = col, force = TRUE)
for (col in c("SEACell", "seacells_leiden", "peak_group"))                     # old AddMetadata.R:102-108
  if (anyNA(getCellColData(proj, col)[, 1])) cleo_fail("E303", paste("NA values in ArchR column", col))

# ── Peaks ────────────────────────────────────────────────────────────────────────────────────────────────────────
pc <- p[["calling"]]
grp_cells <- table(proj$peak_group)
if (identical(source_mode, "call")) {
  proj <- addGroupCoverages(ArchRProj = proj, groupBy = "peak_group",            # old callPeaks.R:87 (groupBy seacells_leiden)
                            minCells = as.integer(pc[["coverage_min_cells"]]), maxCells = as.integer(pc[["coverage_max_cells"]]),
                            minReplicates = as.integer(pc[["min_replicates"]]), maxReplicates = as.integer(pc[["max_replicates"]]),
                            sampleRatio = as.numeric(pc[["sample_ratio"]]))
  proj <- addReproduciblePeakSet(ArchRProj = proj, groupBy = "peak_group", pathToMacs2 = macs2,   # old callPeaks.R:94-98
                                 reproducibility = as.character(pc[["reproducibility"]]),
                                 peaksPerCell = as.integer(pc[["peaks_per_cell"]]), maxPeaks = as.integer(pc[["max_peaks"]]),
                                 minCells = as.integer(pc[["min_cells"]]), cutOff = as.numeric(pc[["q_cutoff"]]),
                                 extendSummits = as.integer(pc[["extend_summits"]]))
  peaks <- getPeakSet(proj)
} else {
  if (!file.exists(user_bed)) cleo_fail("E322", paste("user BED not found:", user_bed))
  peaks <- rtracklayer::import.bed(user_bed)                                # 0-based BED -> 1-based GRanges
  peaks <- GenomicRanges::sort(GenomeInfoDb::sortSeqlevels(peaks))
  bad_chr <- setdiff(unique(as.character(GenomicRanges::seqnames(peaks))), GenomeInfoDb::seqlevels(BSgenome.Hsapiens.UCSC.hg38))
  if (length(bad_chr)) cleo_fail("E322", paste("chromosome names not in hg38 (UCSC style):", paste(head(bad_chr), collapse = ", ")))
  if (anyDuplicated(peaks)) cleo_fail("E322", "duplicated regions in the user BED")
  proj <- addPeakSet(ArchRProj = proj, peakSet = peaks, genomeAnnotation = getGenomeAnnotation(proj), force = TRUE)  # UpdateReferenceMatrix.R:56-61
  peaks <- getPeakSet(proj)
}
if (length(peaks) == 0) cleo_fail("E320", "the peak set is empty")
bl <- getGenomeAnnotation(proj)$blacklist
hit <- IRanges::overlapsAny(peaks, bl, ignore.strand = TRUE)
n_bl <- sum(hit)
remove_bl <- identical(source_mode, "call") || user_bed_remove_bl          # | opt-in
if (n_bl > 0) {
  cat(sprintf("REPORT peaks overlapping the blacklist (%s):\n", if (remove_bl) "removed here" else "kept, user BED as given"))
  print(peaks[hit]); print(IRanges::subsetByOverlaps(bl, peaks[hit]))
}
if (remove_bl) {
  if (n_bl > 0) {
    peaks <- peaks[!hit]
    if (length(peaks) == 0) cleo_fail("E320", "no peaks left after removing the blacklisted ones")
    proj <- addPeakSet(ArchRProj = proj, peakSet = peaks, genomeAnnotation = getGenomeAnnotation(proj), force = TRUE)
    peaks <- getPeakSet(proj)
  }
  if (any(IRanges::overlapsAny(peaks, bl, ignore.strand = TRUE))) cleo_fail("E901", "blacklist peaks left after removal")
}
cat(sprintf("REPORT blacklist: ArchR hg38 blacklist, %d regions; peaks overlapping it: %d of %d (%s)\n", length(bl), n_bl,
            length(hit), if (identical(source_mode, "call")) "called peaks: removed (A-10)"
                         else if (user_bed_remove_bl) "user BED: removed (peaks.user_bed_remove_blacklisted: true)"
                         else "user BED: kept as given (A-8; set peaks.user_bed_remove_blacklisted: true to remove)"))

proj <- addPeakMatrix(proj, ceiling = as.integer(p[["count_ceiling"]]))     # explicit ceiling (ArchR default 4)

# ── Outputs ──────────────────────────────────────────────────────────────────────────────────────────────────────
names(peaks) <- NULL
peaks$name <- cleo_peak_names(peaks)
if (anyDuplicated(peaks$name)) cleo_fail("E320", "duplicated peak names")
w <- GenomicRanges::width(peaks)
cleo_log_count("peaks in the final set", n = length(peaks))
cat("NOTE   peak names are chr_start_end with a 1-based start (old format); peaks.bed and peaks.tsv start0 are 0-based\n")
cat(sprintf("REPORT peak widths: min %d | median %d | max %d (fixed width expected: %d)\n", min(w), as.integer(median(w)), max(w),
            2L * as.integer(pc[["extend_summits"]]) + 1L))
rtracklayer::export.bed(peaks[, "name"], out$bed)                           # 0-based BED
pt <- as.data.frame(peaks); pt$start0 <- pt$start - 1L
pt <- pt[, c("name", "seqnames", "start0", "end", intersect(c("score", "replicateScoreQuantile", "groupScoreQuantile", "Reproducibility",
                                                               "GroupReplicate", "distToGeneStart", "nearestGene", "peakType", "distToTSS",
                                                               "nearestTSS", "GC", "idx"), names(pt)))]
names(pt)[2] <- "chr"
write.table(pt, out$tsv, sep = "\t", quote = FALSE, row.names = FALSE)

cc <- as.data.frame(getCellColData(proj))
grp <- data.frame(peak_group = names(grp_cells), n_cells = as.integer(grp_cells))
grp$sample <- sub("__L[0-9]+$", "", grp$peak_group)
if ("GroupReplicate" %in% names(pt)) {
  called_in <- table(sub("\\._\\.Rep.*$", "", pt$GroupReplicate))
  grp$n_peaks_kept_from_group <- as.integer(called_in[grp$peak_group]); grp$n_peaks_kept_from_group[is.na(grp$n_peaks_kept_from_group)] <- 0L
}
grp$below_min_cells <- grp$n_cells < as.integer(pc[["min_cells"]])
if (any(grp$below_min_cells)) cleo_warn("W321", paste("groups below peaks.calling.min_cells:", paste(grp$peak_group[grp$below_min_cells], collapse = ", ")))
write.table(grp, out$groups, sep = "\t", quote = FALSE, row.names = FALSE)

cc$cell <- rownames(cc)
keep_cols <- intersect(c("cell", "Sample", "SEACell", "metacell_id", "seacells_leiden", "peak_group", "nFrags", "TSSEnrichment",
                         "ReadsInPeaks", "FRIP", "NucleosomeRatio", "BlacklistRatio", "DoubletScore", "DoubletEnrichment"), names(cc))
write.table(cleo_archr_scores_na(cc[, keep_cols]), out$cells, sep = "\t", quote = FALSE, row.names = FALSE)   # FRiP etc.: report only;
# ArchR's -1 doublet scores (sample not scored, W223) written as NA, as in build_atac_arrow.R
cat(sprintf("REPORT FRiP per sample (median): %s\n", paste(tapply(cc$FRIP, cc$Sample, function(x) sprintf("%.3f", median(x))), collapse = " | ")))

saveArchRProject(ArchRProj = proj, outputDirectory = proj_dir, load = FALSE)
cat("\nR session:\n"); print(sessionInfo())
cleo_log_done(snakemake)
