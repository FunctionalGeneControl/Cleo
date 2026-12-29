# Rule mc_count_peaks (ATAC port).
#
# One sample: read the per-cell PeakMatrix (ArchR insertion counts, ceiling 4, made in mc_call_peaks) for this
# sample's kept cells and write it as a plain sparse matrix (Matrix Market, peaks x cells) for the Python step
# mc_aggregate_atac, which sums it per metacell. Port of the "extract counts" half of MetacellingATACmatrices.R
# (Skin = T2D, :39-89) plus the getMatrixFromProject call in UpdateReferenceMatrix.R:75.
# Bug fix: peak names are built from the matrix's OWN rowRanges, then the rows are put in the order of
# peaks.tsv by NAME, and the script stops (E321) unless every row maps one-to-one. The old code pasted names on
# by position and never checked (MetacellingATACmatrices.R:73-85).

log_path <- snakemake@log[[1]]
dir.create(dirname(log_path), recursive = TRUE, showWarnings = FALSE)
con <- file(log_path, open = "wt")
sink(con, split = TRUE); sink(con, type = "message")
on.exit({ try(sink(type = "message"), silent = TRUE); try(sink(), silent = TRUE); try(close(con), silent = TRUE) }, add = TRUE)

common <- file.path(snakemake@scriptdir, "..", "common")
source(file.path(common, "cleo_errors.R")); source(file.path(common, "cleo_log.R")); source(file.path(common, "atac_helpers.R"))
cleo_log_start(snakemake)
set.seed(as.integer(snakemake@params[["seed"]]))
sample <- snakemake@wildcards[["sample"]]

suppressPackageStartupMessages({ library(ArchR); library(Matrix) })
addArchRThreads(as.integer(snakemake@params[["threads"]]))
proj_dir <- cleo_abs(snakemake@input[["project"]])
peaks_tsv <- read.delim(snakemake@input[["peaks_tsv"]], colClasses = c(name = "character"))
mtx <- sub("\\.gz$", "", cleo_abs(snakemake@output[["mtx"]]))            # absolute: we setwd() below
barcodes_out <- cleo_abs(snakemake@output[["barcodes"]])
dir.create(dirname(mtx), recursive = TRUE, showWarnings = FALSE)
setwd(dirname(mtx))           # ArchRLogs/ go next to this sample's outputs, not the workflow root
proj <- loadArchRProject(path = proj_dir, force = FALSE, showLogo = FALSE)   # read-only use

cc <- getCellColData(proj)
cells <- rownames(cc)[cc$Sample == sample]
if (length(cells) == 0) cleo_fail("E303", sprintf("%s: no cells of this sample in the global ArchR project", sample))
arrow <- getArrowFiles(proj)[sample]
if (is.na(arrow)) cleo_fail("E303", sprintf("%s: no Arrow file for this sample in the project", sample))

se <- getMatrixFromArrow(ArrowFile = arrow, useMatrix = "PeakMatrix", cellNames = cells, ArchRProj = proj)
counts <- assay(se)
rn <- cleo_peak_names(rowRanges(se))                                       # names from the matrix itself
if (anyDuplicated(rn)) cleo_fail("E321", sprintf("%s: duplicated peak ranges in the PeakMatrix", sample))
o <- match(peaks_tsv$name, rn)
if (anyNA(o) || length(rn) != nrow(peaks_tsv))
  cleo_fail("E321", sprintf("%s: PeakMatrix rows (%d) and peaks.tsv (%d) do not match one-to-one (%d peaks missing)",
                            sample, length(rn), nrow(peaks_tsv), sum(is.na(o))))
same_order <- identical(o, seq_along(o))
cat(sprintf("CHECK  PeakMatrix row order equals the peak set order: %s (rows are re-ordered by name either way)\n", same_order))
counts <- counts[o, , drop = FALSE]
rownames(counts) <- peaks_tsv$name
stopifnot(identical(rownames(counts), peaks_tsv$name))

if (!identical(sort(colnames(counts)), sort(cells))) cleo_fail("E303", sprintf("%s: PeakMatrix cells differ from the project cells", sample))
counts <- counts[, cells, drop = FALSE]
barcodes <- cleo_strip_cell_names(sample, colnames(counts))
mx <- max(counts)
if (mx > as.integer(snakemake@params[["count_ceiling"]])) cleo_fail("E321", sprintf("%s: a count of %d exceeds the ceiling", sample, mx))
cleo_log_count("cells x peaks", n = sprintf("%d x %d, %d non-zero, total %s", ncol(counts), nrow(counts), length(counts@x), format(sum(counts), big.mark = ",")))

Matrix::writeMM(as(counts, "CsparseMatrix"), mtx)                         # peaks (rows, peaks.tsv order) x cells (columns)
if (system2("gzip", c("-f", shQuote(mtx))) != 0) cleo_fail("E901", "gzip failed")
writeLines(barcodes, barcodes_out)
cleo_log_done(snakemake)
