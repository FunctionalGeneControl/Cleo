# Small pure helpers shared by the ATAC R scripts (ATAC port).
# Small pure helpers shared by the ATAC R scripts. No ArchR calls here, so tests/test_atac_helpers.R can test them
# without a real ArchR project. Every helper says where its rule comes from (old file:line or a decision).

# ArchR names a cell "<sample>#<barcode>". The RNA side writes barcodes WITHOUT the prefix and keeps the "-1"
# (fragments barcodes look like CCGCCAACAATTATGC-1).
# Exact copy of the old rule: rownames(mc_allo) <- paste0(sample_name, "#", rownames(mc_allo))  (T2D AddMetadata.R:54)
cleo_archr_cell_names <- function(sample, barcodes) {
  if (any(grepl("#", barcodes, fixed = TRUE))) stop("barcodes already carry a 'sample#' prefix")
  paste0(sample, "#", barcodes)
}

# Inverse of the above, with a check that every name belongs to this sample.
cleo_strip_cell_names <- function(sample, cell_names) {
  pre <- paste0(sample, "#")
  ok <- startsWith(cell_names, pre)
  if (!all(ok)) stop(sum(!ok), " cell names do not start with '", pre, "', e.g. ", cell_names[!ok][1])
  substring(cell_names, nchar(pre) + 1L)
}

# Peak-calling group = sample x metacell Leiden cluster. The old code grouped by
# seacells_leiden inside ONE sample (T2D callPeaks.R:87, :96); in one global project the cluster numbers of
# different samples would collide, so the sample is part of the label. "__L" cannot occur inside a Leiden label
# (digits only), so the mapping (sample, leiden) -> label is one-to-one.
cleo_peak_group <- function(sample, leiden) {
  leiden <- as.character(leiden)
  if (any(is.na(leiden) | leiden == "")) stop("empty seacells_leiden labels")
  if (any(!grepl("^[0-9]+$", leiden))) stop("seacells_leiden labels must be whole numbers, e.g. ", leiden[!grepl("^[0-9]+$", leiden)][1])
  paste0(sample, "__L", leiden)
}

# Peak name, same format as the old matrices: paste(seqnames, start, end, sep = "_") with the GRanges (1-based)
# start (T2D MetacellingATACmatrices.R:73-75). The BED file is 0-based, so name start = BED start + 1.
cleo_peak_names <- function(gr) {
  paste(as.character(GenomicRanges::seqnames(gr)), GenomicRanges::start(gr), GenomicRanges::end(gr), sep = "_")
}

# Peak names must come from the count matrix's OWN row ranges, and must match the project's peak set
# exactly (old code pasted names on by position, never checked: T2D MetacellingATACmatrices.R:73-85).
# Returns TRUE or a character string describing the first mismatch.
cleo_same_ranges <- function(a, b) {
  if (length(a) != length(b)) return(sprintf("lengths differ: %d vs %d", length(a), length(b)))
  sa <- as.character(GenomicRanges::seqnames(a)); sb <- as.character(GenomicRanges::seqnames(b))
  bad <- which(sa != sb | GenomicRanges::start(a) != GenomicRanges::start(b) | GenomicRanges::end(a) != GenomicRanges::end(b))
  if (length(bad)) return(sprintf("%d rows differ; first at row %d: %s:%d-%d vs %s:%d-%d", length(bad), bad[1],
                                  sa[bad[1]], GenomicRanges::start(a)[bad[1]], GenomicRanges::end(a)[bad[1]],
                                  sb[bad[1]], GenomicRanges::start(b)[bad[1]], GenomicRanges::end(b)[bad[1]]))
  TRUE
}

# ArchR's filterDoublets removes, per sample, up to filterRatio * n * n / 1e5 cells (only those with
# DoubletEnrichment >= cutEnrich), read from the ArchR 1.0.3 source:  head(rownames(x), filterRatio * n * (n/1e+05)).
# Used ONLY for the log line "expected maximum"; the calls themselves come from ArchR::filterDoublets.
cleo_archr_doublet_cap <- function(n, filter_ratio = 1) floor(filter_ratio * n * (n / 1e5))

# Absolute path for a file that may not exist yet (normalizePath returns relative paths unchanged for missing
# files). Needed because the ArchR scripts setwd() into the output folder, as the old scripts did.
cleo_abs <- function(path) if (startsWith(path, "/")) path else file.path(getwd(), path)

# ── Fragment counting by Cleo ─────────────────────────────────────────────────
# Fragments files name chromosomes UCSC-style ("chr1" ... "chrY", "chrM": Cell Ranger's GRCh38 reference, the monocyte
# files) or Ensembl-style ("1" ... "Y", "MT": the T2D Cell Ranger files, e.g. "1 10006 10222
# ACGGTTTAGTTACCGG-1 1 +", 6 columns). ArchR 1.0.3 reads both: .tabixToTmp asks tabix for each chunk of its chromSizes
# ("chr1" ...); when that fails it retries with .convertGRSeqnames(method = "remove") = gsub("chr", "", seqnames) and
# logs "found fragments when removed chromosome prefix". So Cleo accepts the same two spellings of ArchR's chromosomes.
cleo_fragment_chrom_names <- function(archr_chroms) unique(c(archr_chroms, gsub("chr", "", archr_chroms, fixed = TRUE)))
# Mitochondrion: ArchR never reads it from the fragments file (its chromSizes are chr1-22, X, Y). Its own list of
# Ensembl names (.import10xToSE: c(1:22, "X", "Y", "MT")) uses "MT"; UCSC / Cell Ranger GRCh38 use "chrM".
CLEO_MITO_CHROMS <- c("chrM", "MT")

# One streaming pass over the fragments file (gzip | awk, valid barcodes only, constant memory). Columns 1 (chromosome)
# and 4 (barcode) are read; any further columns (count, strand, ...) are ignored. One fragment = one line, as ArchR
# counts them. Returns a data.frame barcode / frags_in_file / frags_chrM / frags_archr_chroms (only barcodes with at
# least one fragment), or NULL if gzip | awk failed.
cleo_count_fragments <- function(fragments, valid_path, archr_chroms, out_tsv, mito_chroms = CLEO_MITO_CHROMS) {
  awk_prog <- paste(
    'BEGIN { FS = OFS = "\t"; n = split(chroms, c, ","); for (i = 1; i <= n; i++) keep[c[i]] = 1;',
    '        n = split(mitos, mm, ","); for (i = 1; i <= n; i++) mito[mm[i]] = 1 }',
    'NR == FNR { v[$1] = 1; next }',
    '($4 in v) { t[$4]++; if ($1 in mito) m[$4]++; if ($1 in keep) a[$4]++ }',
    'END { for (b in t) print b, t[b], m[b] + 0, a[b] + 0 }')
  cmd <- sprintf("set -o pipefail; gzip -dc %s | awk -v chroms=%s -v mitos=%s %s %s - > %s", shQuote(fragments),
                 shQuote(paste(cleo_fragment_chrom_names(archr_chroms), collapse = ",")),
                 shQuote(paste(mito_chroms, collapse = ",")), shQuote(awk_prog), shQuote(valid_path), shQuote(out_tsv))
  if (system2("bash", c("-c", shQuote(cmd))) != 0) return(NULL)
  fc <- read.delim(out_tsv, header = FALSE, col.names = c("barcode", "frags_in_file", "frags_chrM", "frags_archr_chroms"),
                   colClasses = c("character", "numeric", "numeric", "numeric"))
  unlink(out_tsv)
  fc
}

# Cleo's count on ArchR's chromosomes vs ArchR's nFrags, for the cells in ArchR's Pre-Filter metadata.
# Cleo >= nFrags is expected (nFrags leaves out fragments < 10 bp or > 2000 bp). Cleo < nFrags is REPORTED (count and
# largest gap), not a stop: the real monocyte tables have 5 cells 1-5 fragments below ArchR (cause UNVERIFIED).
# all_zero = Cleo found 0 fragments on ArchR's chromosomes for every cell while ArchR read fragments: Cleo cannot read
# the chromosome names (older tables); the script stops on it (CLEO-E223).
cleo_fragment_count_check <- function(cleo, archr) {
  stopifnot(length(cleo) == length(archr), !anyNA(cleo), !anyNA(archr))
  lt <- cleo < archr
  list(n = length(cleo), n_eq = sum(cleo == archr), n_gt = sum(cleo > archr), n_lt = sum(lt),
       max_gap = if (any(lt)) max(archr[lt] - cleo[lt]) else 0, first_lt = if (any(lt)) which(lt)[1] else NA_integer_,
       all_zero = length(cleo) > 0 && all(cleo == 0) && any(archr > 0))
}

# ArchR writes -1 as DoubletScore / DoubletEnrichment when it refuses to score a sample (ArchR 1.0.3 .addDoubScores).
# Real scores and enrichments are >= 0, so -1 always means "not scored": Cleo writes NA.
cleo_archr_scores_na <- function(df) {
  for (col in intersect(c("DoubletScore", "DoubletEnrichment"), names(df))) df[[col]][!is.na(df[[col]]) & df[[col]] == -1] <- NA
  df
}
