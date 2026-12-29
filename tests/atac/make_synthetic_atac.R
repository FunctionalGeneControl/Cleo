# Synthetic 10x-multiome-like ATAC fragments for laptop tests (NO real data). Seeded.
# Usage: Rscript tests/atac/make_synthetic_atac.R <outdir> [cells_per_type]
# Per sample (S1, S2): 3 cell types x n cells ("good": 25% of fragments at real hg38 TSSs, 35% at type-specific
# loci, 40% background), 30 doublets (two cells of different types merged), 40 low-quality cells (background only ->
# TSS enrichment ~1), 150 "junk" barcodes that are NOT in the valid list (ambient-like but TSS-rich, so they would
# pass ATAC QC without validBarcodes). chr1-chr3 only.
# Added for the fragment-range and chrM checks, drawn from a SEPARATE seeded stream so every cell above is unchanged:
# 5 "lowFrag" cells (~300 fragments: below minFrags 1000) and 3 "highFrag" cells (110,000 fragments: above maxFrags
# 1e5), both in the valid list; plus chrM fragments (which ArchR never reads): good cells ~3 % of their fragments,
# lowTSS cells ~25 % (dead-cell-like), so the chrM fraction report has something to show. Writes, per sample:
#   <S>_atac_fragments.tsv.gz (+ .tbi), <S>.valid_barcodes.txt, <S>.truth.tsv (barcode, kind, type)
suppressPackageStartupMessages({library(data.table); library(ArchR)})
args <- commandArgs(TRUE); outdir <- args[1]; n_per_type <- if (length(args) > 1) as.integer(args[2]) else 150L
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
set.seed(42)
data("geneAnnoHg38", package = "ArchR")
tss <- geneAnnoHg38$TSS
chroms <- c("chr1", "chr2", "chr3")
clen <- c(chr1 = 248956422, chr2 = 242193529, chr3 = 198295559)
tss <- tss[as.character(GenomicRanges::seqnames(tss)) %in% chroms]
tss_df <- data.table(chr = as.character(GenomicRanges::seqnames(tss)), pos = GenomicRanges::start(tss))
tss_df <- tss_df[sample(.N, 3000)]
# type-specific loci (away from TSS sets, random)
mk_loci <- function(n) data.table(chr = sample(chroms, n, TRUE, prob = clen / sum(clen)))[, pos := as.integer(runif(.N, 1e6, clen[chr] - 1e6))]
loci <- list(A = mk_loci(400), B = mk_loci(400), C = mk_loci(400))
rand_bc <- function(n) paste0(replicate(n, paste(sample(c("A","C","G","T"), 16, TRUE), collapse = "")), "-1")
flen <- function(n) as.integer(pmin(pmax(c(rnorm(ceiling(n*0.6), 90, 25), rnorm(n, 200, 30))[sample(seq_len(ceiling(n*0.6) + n), n)], 20), 800))
frag_at <- function(centres, n, jitter) {
  i <- sample(nrow(centres), n, TRUE); L <- flen(n)
  mid <- centres$pos[i] + as.integer(rnorm(n, 0, jitter))
  data.table(chr = centres$chr[i], start = pmax(1L, mid - L %/% 2L), end = pmax(1L, mid - L %/% 2L) + L)
}
background <- function(n) { chr <- sample(chroms, n, TRUE, prob = clen / sum(clen)); L <- flen(n)
  s <- as.integer(runif(n, 1e4, clen[chr] - 1e4)); data.table(chr = chr, start = s, end = s + L) }
cell_frags <- function(type, nfrag, quality = "good") {
  if (quality == "low") return(background(nfrag))
  rbind(frag_at(tss_df, round(nfrag * 0.25), 40), frag_at(loci[[type]], round(nfrag * 0.35), 80), background(round(nfrag * 0.40)))
}
for (s in c("S1", "S2")) {
  rows <- list(); truth <- list(); k <- 0
  add <- function(bc, f, kind, type) { k <<- k + 1; f[, barcode := bc]; rows[[k]] <<- f; truth[[k]] <<- data.table(barcode = bc, kind = kind, type = type) }
  for (ty in c("A", "B", "C")) for (bc in rand_bc(n_per_type)) add(bc, cell_frags(ty, as.integer(runif(1, 2500, 6000))), "good", ty)
  for (bc in rand_bc(30)) { t2 <- sample(c("A","B","C"), 2); add(bc, rbind(cell_frags(t2[1], 4000), cell_frags(t2[2], 4000)), "doublet", paste(t2, collapse = "+")) }
  for (bc in rand_bc(40)) add(bc, cell_frags("A", as.integer(runif(1, 2000, 4000)), "low"), "lowTSS", NA)
  for (bc in rand_bc(150)) add(bc, cell_frags(sample(c("A","B","C"), 1), as.integer(runif(1, 1500, 3000))), "junk_not_valid", NA)
  main_seed <- .Random.seed               # separate stream; the main RNG state is restored right after
  extra <- local({
    set.seed(1000L + match(s, c("S1", "S2")))
    tr0 <- rbindlist(truth)
    chrM_frags <- function(n) { L <- flen(n); st <- as.integer(runif(n, 1, 16569 - 900)); data.table(chr = "chrM", start = st, end = st + L) }
    add_rows <- list(); add_truth <- list()
    for (i in which(tr0$kind %in% c("good", "lowTSS"))) {
      nf <- nrow(rows[[i]]); frac <- if (tr0$kind[i] == "good") 0.03 else 0.25
      add_rows[[length(add_rows) + 1]] <- chrM_frags(max(1L, round(nf * frac / (1 - frac))))[, barcode := tr0$barcode[i]]
    }
    for (bc in rand_bc(5)) { f <- cell_frags("A", 300L); f[, barcode := bc]; add_rows[[length(add_rows) + 1]] <- f
      add_truth[[length(add_truth) + 1]] <- data.table(barcode = bc, kind = "lowFrag", type = "A") }
    for (bc in rand_bc(3)) { f <- cell_frags("B", 110000L); f[, barcode := bc]; add_rows[[length(add_rows) + 1]] <- f
      add_truth[[length(add_truth) + 1]] <- data.table(barcode = bc, kind = "highFrag", type = "B") }
    list(rows = rbindlist(add_rows, use.names = TRUE), truth = rbindlist(add_truth))
  })
  assign(".Random.seed", main_seed, envir = .GlobalEnv)
  fr <- rbindlist(c(rows, list(extra$rows)), use.names = TRUE); fr[, count := 1L]
  fr[, start := start - 1L]  # 10x fragments files are 0-based starts
  setorder(fr, chr, start, end)
  tsv <- file.path(outdir, paste0(s, "_atac_fragments.tsv"))
  fwrite(fr[, .(chr, start, end, barcode, count)], tsv, sep = "\t", col.names = FALSE)
  system2("bgzip", c("-f", tsv)); system2("tabix", c("-f", "-p", "bed", paste0(tsv, ".gz")))
  tr <- rbindlist(truth)
  valid <- c(tr[kind != "junk_not_valid", barcode], rand_bc(20))   # + 20 RNA barcodes with no ATAC at all
  tr <- rbind(tr, extra$truth); fwrite(tr, file.path(outdir, paste0(s, ".truth.tsv")), sep = "\t")
  writeLines(c(sample(valid), extra$truth$barcode), file.path(outdir, paste0(s, ".valid_barcodes.txt")))
  cat(s, ": fragments", nrow(fr), "| barcodes", nrow(tr), "| valid", length(valid) + nrow(extra$truth), "\n")
}
