# Builds the frozen TSS table of module 05 (resource tss_annotation_hg38).
# NOT a pipeline rule: run once, then put the file on Zenodo / into resources.cache_dir (resources/manifest.yaml).
#
#   Rscript workflow/scripts/05_cleo/builders/build_tss_annotation.R <TxDb sqlite> <org.Hs.eg.db sqlite> <out_dir>
#
# Inputs = the sqlite files INSIDE the two official Bioconductor 3.22 annotation tarballs (md5s checked below):
#   TxDb.Hsapiens.UCSC.hg38.knownGene_3.22.0.tar.gz (md5 64fea411d71ab36262bf87a9bee33d6b)
#     -> TxDb.Hsapiens.UCSC.hg38.knownGene/inst/extdata/TxDb.Hsapiens.UCSC.hg38.knownGene.sqlite
#   org.Hs.eg.db_3.22.0.tar.gz (md5 e80cac6ec018a95aea4f7530350e80a2) -> org.Hs.eg.db/inst/extdata/org.Hs.eg.sqlite
#   (https://bioconductor.org/packages/3.22/data/annotation/src/contrib/<name>_<version>.tar.gz)
# Why these versions: they (and TxDb 3.21.0) reproduce Skin's logged TSS numbers and the 245 features; the laptop's 3.20.0
# gives 250. Skin's own env was unpinned (UNVERIFIED which it had).
# Recipe = Skin featureSelection.R:91-97 exactly:
#   tx  <- transcriptsBy(TxDb, by = "gene"); txu <- unlist(tx)     (transcripts WITH a gene id; names = Entrez ids)
#   TSS = resize(txu, width = 1, fix = "start")                      (strand-aware: the 5' end)
#   gene symbol = org.Hs.eg.db ENTREZID -> SYMBOL (NA when there is none; those TSSs still count for the 2 kb filter)
# One row per transcript, in txu order. THE ROW ORDER MATTERS: Skin keeps only the FIRST gene at a TSS position shared by
# two variable genes (unique() on GRanges ignores the gene column), so select_features.R reads the rows in file order.
# Output: tss_knownGene_hg38.tsv.gz = chr, tss (1-based), strand, entrez_id, gene; gzip -n -9 (no time stamp, so the md5
# is stable). Prints both md5s for the manifest.
suppressPackageStartupMessages({ library(AnnotationDbi); library(GenomicFeatures); library(GenomicRanges) })
a <- commandArgs(TRUE); if (length(a) != 3) stop("usage: Rscript build_tss_annotation.R <TxDb sqlite> <org.Hs.eg.db sqlite> <out_dir>")
MD5 <- c(txdb = "9ecff7bec4dd5349a7010bd7405355c2", org = "fc3371412d91cd6ab3ca6cb664097ba9")   # sqlite files of the 3.22.0 tarballs
for (i in 1:2) {
  m <- unname(tools::md5sum(a[i])); cat(names(MD5)[i], a[i], "md5", m, "\n")
  if (!identical(m, MD5[[i]])) stop(sprintf("%s md5 %s, expected %s (another Bioconductor release?)", a[i], m, MD5[[i]]))
}
txdb <- loadDb(a[1]); org <- loadDb(a[2])
txu <- unlist(transcriptsBy(txdb, by = "gene")); eid <- names(txu)
sym <- suppressMessages(AnnotationDbi::select(org, keys = unique(eid), keytype = "ENTREZID", columns = "SYMBOL"))
if (anyDuplicated(sym$ENTREZID)) stop("org.Hs.eg.db maps an Entrez id to more than one symbol")
tss <- resize(txu, width = 1, fix = "start")
out <- data.frame(chr = as.character(seqnames(tss)), tss = start(tss), strand = as.character(strand(tss)),
                  entrez_id = eid, gene = sym$SYMBOL[match(eid, sym$ENTREZID)], stringsAsFactors = FALSE)
dir.create(a[3], recursive = TRUE, showWarnings = FALSE)
f <- file.path(a[3], "tss_knownGene_hg38.tsv")
write.table(out, f, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
md5_unzipped <- unname(tools::md5sum(f))
if (system2("gzip", c("-n", "-9", "-f", shQuote(f))) != 0) stop("gzip failed")
cat(sprintf("%d transcript TSSs | %d unique positions (chr, tss, strand) | %d with a gene symbol | %d genes\n", nrow(out),
            sum(!duplicated(out[, c("chr", "tss", "strand")])), sum(!is.na(out$gene)), length(unique(na.omit(out$gene)))))
cat(sprintf("tss_knownGene_hg38.tsv.gz  md5 %s  md5_unzipped %s\n", unname(tools::md5sum(paste0(f, ".gz"))), md5_unzipped))
cat("R", R.version.string, "| GenomicFeatures", as.character(packageVersion("GenomicFeatures")),
    "| AnnotationDbi", as.character(packageVersion("AnnotationDbi")), "\n")
