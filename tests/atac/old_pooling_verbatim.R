# The OLD pooling code, copied verbatim from Skin/T2D MetacellingATACmatrices.R:55-59, :93-111, :119-126
# (only the inputs are replaced by toy files). Used by test_aggregate_atac.py to check that the new Python
# aggregation gives the same numbers as the old R loop.
# Usage: Rscript old_pooling_verbatim.R <counts.mtx (peaks x cells)> <cells.tsv: Cell, SEACell> <out_dir>
suppressPackageStartupMessages(library(Matrix))
a <- commandArgs(TRUE)
counts <- as.matrix(readMM(a[1]))
cellsdf <- read.delim(a[2], colClasses = "character")
atac_cells <- readLines(file.path(dirname(a[1]), "atac_cells.txt"))
colnames(counts) <- atac_cells
rownames(counts) <- paste0("peak", seq_len(nrow(counts)))
# Stand-in for the ArchR project columns. In the old pipeline the project only holds cells that are BOTH in the
# barcode map AND passed ATAC QC (AddMetadata.R:61-81 subsets to them), so metacells without any ATAC cell never
# appear in df at all (they are then dropped from RNA too: multiome_metasobj.R:77-86 keeps only shared metacells).
in_atac <- cellsdf$Cell %in% atac_cells
proj <- list(cellNames = cellsdf$Cell[in_atac], SEACell = cellsdf$SEACell[in_atac])

# ---- verbatim from here (MetacellingATACmatrices.R) ----
df <- data.frame(
  Cell = proj$cellNames,
  SEACell = proj$SEACell,
  stringsAsFactors = FALSE
)
resMat = matrix(nrow=nrow(counts), ncol=length(unique(df$SEACell)))
rownames(resMat) = rownames(counts)
colnames(resMat) = unique(df$SEACell)
for(seacell in unique(df$SEACell)){
  barcodes <- df$Cell[df$SEACell == seacell]
  barcodesInAtac = barcodes[barcodes %in% colnames(counts)]
  if(length(barcodesInAtac)==1) resMat[, seacell] = counts[,  barcodesInAtac]
  if(length(barcodesInAtac)>1) resMat[, seacell] = rowSums(counts[,  barcodesInAtac])
  # if (length(barcodesInAtac)==0 then do nothing (skip)
}
allocation_df <- data.frame(
  SEACell = unique(df$SEACell),
  n_ATAC_barcodes = sapply(unique(df$SEACell), function(seacell) {
    barcodes <- df$Cell[df$SEACell == seacell]
    length(barcodes[barcodes %in% colnames(counts)])
  }),
  stringsAsFactors = FALSE
)
# ---- end verbatim ----
write.table(resMat, file.path(a[3], "old_resMat.tsv"), sep = "\t", quote = FALSE, na = "NA")
write.table(allocation_df, file.path(a[3], "old_allocations.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
