# Unit tests for workflow/scripts/common/atac_helpers.R (pure logic, no ArchR project needed).
# Run: Rscript tests/atac/test_atac_helpers.R   (from the repo root)
suppressPackageStartupMessages({ library(testthat); library(GenomicRanges) })
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(here, "..", "..", "workflow", "scripts", "common", "atac_helpers.R"))

test_that("barcode prefix is exactly the old AddMetadata.R:54 rule and keeps -1", {
  bc <- c("CCGCCAACAATTATGC-1", "AAACAGCCAAACAACA-1")
  expect_equal(cleo_archr_cell_names("GroupB_D0001_F", bc), paste0("GroupB_D0001_F", "#", bc))   # verbatim old expression
  expect_equal(cleo_strip_cell_names("GroupB_D0001_F", cleo_archr_cell_names("GroupB_D0001_F", bc)), bc)
  expect_error(cleo_archr_cell_names("S1", "S1#AAAC-1"))           # double prefix refused
  expect_error(cleo_strip_cell_names("S1", c("S1#A-1", "S2#B-1")))  # other sample refused
  expect_error(cleo_strip_cell_names("S1", "S10#A-1"))              # prefix match is exact (S1 vs S10)
})

test_that("peak groups are one-to-one for (sample, leiden), even with tricky sample names", {
  s <- c("S", "S", "S_L1", "S__L1", "A+B.1-x")
  l <- c("10", "1", "0", "0", "3")
  g <- cleo_peak_group(s, l)
  expect_equal(length(unique(g)), length(unique(paste(s, l))))
  expect_equal(g[1], "S__L10")
  expect_error(cleo_peak_group("S", NA))
  expect_error(cleo_peak_group("S", "1a"))
})

test_that("peak names match the old chr_start_end format (1-based start)", {
  gr <- GRanges(c("chr1", "chr2"), IRanges(c(100, 2001), width = 501))
  expect_equal(cleo_peak_names(gr), c("chr1_100_600", "chr2_2001_2501"))
})

test_that("row-21 check catches a different order", {
  a <- GRanges(c("chr1", "chr1", "chr2"), IRanges(c(1, 1000, 5), width = 501))
  expect_true(cleo_same_ranges(a, a))
  expect_match(cleo_same_ranges(a, a[c(2, 1, 3)]), "2 rows differ")
  expect_match(cleo_same_ranges(a, a[1:2]), "lengths differ")
})

test_that("doublet cap = ArchR filterDoublets head(n * n/1e5) (ArchR 1.0.3 source)", {
  for (n in c(10, 480, 1175, 2205, 8100, 12068)) {
    expect_equal(cleo_archr_doublet_cap(n), length(head(seq_len(n), 1 * n * (n / 1e5))))   # ArchR's own expression
  }
  expect_equal(cleo_archr_doublet_cap(12068), 1456)   # ~12 % of 12,068 cells
  expect_equal(cleo_archr_doublet_cap(1175), 13)      # ~1 % at 1,175 cells (n = all QC1 cells of the sample)
})

test_that("cleo_abs makes relative paths absolute", {
  expect_equal(cleo_abs("/a/b"), "/a/b")
  expect_equal(cleo_abs("a/b"), file.path(getwd(), "a/b"))
})

# ── Fragment counting ──────────────────────────────────────────────────────────────────
ARCHR_HG38 <- paste0("chr", c(1:22, "X", "Y"))   # = seqnames(getChromSizes()) after addArchRGenome("hg38"), ArchR 1.0.3
write_fragments <- function(lines) {
  f <- tempfile(fileext = ".tsv.gz"); con <- gzfile(f, "w"); writeLines(lines, con); close(con); f
}
count <- function(lines, valid = c("AAA-1", "CCC-1", "GGG-1")) {
  v <- tempfile(); writeLines(valid, v)
  fc <- cleo_count_fragments(write_fragments(lines), v, ARCHR_HG38, tempfile())
  fc[order(fc$barcode), , drop = FALSE]
}

test_that("Ensembl-named 6-column fragments (T2D Cell Ranger style) are counted like UCSC-named ones", {
  # Ensembl style as on the cluster (cat -A of a T2D file): "1^I10006^I10222^IACGGTTTAGTTACCGG-1^I1^I+$"
  ens <- c("# id=fixture", "# reference_path=/ref/GRCh38",
           "1\t10006\t10222\tAAA-1\t1\t+", "1\t10100\t10300\tAAA-1\t2\t-", "X\t500\t700\tAAA-1\t1\t+",
           "MT\t10\t200\tAAA-1\t1\t+", "KI270728.1\t5\t90\tAAA-1\t1\t+",          # mito + an unplaced contig
           "22\t1000\t1200\tCCC-1\t1\t+", "Y\t3000\t3100\tCCC-1\t1\t-",
           "2\t100\t300\tTTT-1\t1\t+")                                             # not a valid barcode
  ucsc <- c("chr1\t10006\t10222\tAAA-1\t1", "chr1\t10100\t10300\tAAA-1\t2", "chrX\t500\t700\tAAA-1\t1",
            "chrM\t10\t200\tAAA-1\t1", "chrUn_KI270728v1\t5\t90\tAAA-1\t1",
            "chr22\t1000\t1200\tCCC-1\t1", "chrY\t3000\t3100\tCCC-1\t1", "chr2\t100\t300\tTTT-1\t1")
  e <- count(ens); u <- count(ucsc); rownames(e) <- rownames(u) <- NULL
  expect_equal(e$barcode, c("AAA-1", "CCC-1"))           # GGG-1 has no fragment, TTT-1 is not valid
  expect_equal(e$frags_in_file, c(5, 2))                 # every line of the barcode, any chromosome
  expect_equal(e$frags_chrM, c(1, 0))                    # MT counted as mitochondrial
  expect_equal(e$frags_archr_chroms, c(3, 2))            # 1, X / 22, Y = ArchR's chromosomes; MT and the contig are not
  expect_equal(e, u)                                     # the two naming styles give the same counts
  # before the fix only "chr1".."chrY" / "chrM" matched: the T2D files gave 0 on ArchR's chromosomes and 0 chrM
  expect_equal(cleo_fragment_chrom_names(ARCHR_HG38), c(ARCHR_HG38, c(1:22, "X", "Y")))
  expect_equal(CLEO_MITO_CHROMS, c("chrM", "MT"))
  expect_false("chrMT" %in% c(cleo_fragment_chrom_names(ARCHR_HG38), CLEO_MITO_CHROMS))   # not a name ArchR reads
  expect_null(suppressWarnings(cleo_count_fragments(tempfile(fileext = ".gz"), tempfile(), ARCHR_HG38, tempfile())))   # missing file
})

test_that("Cleo vs ArchR nFrags: smaller = reported (count + largest gap), all zero = flagged", {
  ch <- cleo_fragment_count_check(c(10, 12, 9, 7), c(10, 11, 10, 9))
  expect_equal(c(ch$n, ch$n_eq, ch$n_gt, ch$n_lt, ch$max_gap, ch$first_lt), c(4, 1, 1, 2, 2, 3))
  expect_false(ch$all_zero)
  expect_true(cleo_fragment_count_check(c(0, 0), c(5000, 1200))$all_zero)
  expect_false(cleo_fragment_count_check(c(0, 3), c(5000, 1200))$all_zero)
  expect_false(cleo_fragment_count_check(numeric(0), numeric(0))$all_zero)
  expect_error(cleo_fragment_count_check(c(1, NA), c(1, 2)))
})

test_that("real ATAC QC tables of 14 Oct: monocytes = report only; T2D (old parser) = flagged", {
  # Laptop copies, outside the repo: set CLEO_REAL_ATAC_QC_DIR to the folder holding monocytes/ and T2D/.
  d <- Sys.getenv("CLEO_REAL_ATAC_QC_DIR")
  skip_if(!nzchar(d) || !dir.exists(d), "CLEO_REAL_ATAC_QC_DIR not set")
  chk <- function(ds) lapply(Sys.glob(file.path(d, ds, "*.atac_qc_cells.tsv")), function(f) {
    t <- read.delim(f); pf <- t$in_arrow_prefilter; cleo_fragment_count_check(t$frags_archr_chroms[pf], t$nFrags[pf]) })
  mono <- chk("monocytes"); t2d <- chk("T2D")
  expect_equal(length(mono), 7); expect_equal(length(t2d), 19)
  expect_false(any(sapply(mono, `[[`, "all_zero")))
  expect_equal(sum(sapply(mono, `[[`, "n_lt")), 5)          # 5 cells in 3 samples, each 1 fragment below ArchR
  expect_equal(sum(sapply(mono, `[[`, "n_lt") > 0), 3)
  expect_equal(max(sapply(mono, `[[`, "max_gap")), 1)
  expect_true(all(sapply(t2d, `[[`, "all_zero")))           # every T2D sample would stop with E223
})

test_that("ArchR's -1 doublet scores become NA (refused sample, W223); real scores stay", {
  df <- data.frame(cell = c("a", "b", "c"), DoubletScore = c(-1, 2.5, NA), DoubletEnrichment = c(-1, 0, 1.2), nFrags = c(-1, 5, 6))
  out <- cleo_archr_scores_na(df)
  expect_equal(out$DoubletScore, c(NA, 2.5, NA)); expect_equal(out$DoubletEnrichment, c(NA, 0, 1.2))
  expect_equal(out$nFrags, c(-1, 5, 6))                     # other columns untouched
  expect_equal(cleo_archr_scores_na(df[, c("cell", "nFrags")]), df[, c("cell", "nFrags")])   # no score columns: no-op
})
cat("ALL R HELPER TESTS PASSED\n")
