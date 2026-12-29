# Skin reproduction of module 03, step 1 of 3: export the UNFILTERED Skin metacell counts.
# Usage: Rscript export_skin_counts.R <dir with KerS{1,2}_with_HVGs_HVP.rds> <out_dir>
# Input: the Skin analysis inputs' metacell_objects/KerS{1,2}_with_HVGs_HVP.rds (md5
#   77d3e04f44e9b4553f65c2161a66ea69 / 2078e4e768f2d3fc67f9bc224d919144, checked below).
# Uses the assays RNA_Normal (16,384 genes) and ATAC_Normal (65,536 GRETA peaks): Skin's fixed feature universe BEFORE
# its >= 10 % detection filter (the Skin reproduction uses Skin's exact inputs). The
# assays RNA / ATAC in these objects are already filtered, so they would never exercise the filter.
# Writes per sample: counts (features x metacells, Matrix Market), 'data' (Seurat "RC" = CP10k, NOT logged:,
# build_skin_h5mu.py writes X = log1p of it = Skin's LogNormalize 'data' of the RNA / ATAC assays), feature and
# metacell names; Skin's stored VST statistics of its filtered assays; and the GRETA peak BED with Skin's coordinate reading: "chr1-9930-10430" -> chr1 9930 10430,
# name = the GRETA name (= the ATAC feature names), so the overlap reproduces Skin's bedtools step (4,899).
suppressPackageStartupMessages({ library(Seurat); library(Matrix) })
a <- commandArgs(TRUE); obj_dir <- a[1]; out <- a[2]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
md5_expected <- c(KerS1 = "77d3e04f44e9b4553f65c2161a66ea69", KerS2 = "2078e4e768f2d3fc67f9bc224d919144")
peaks_all <- NULL
for (s in names(md5_expected)) {
  f <- file.path(obj_dir, paste0(s, "_with_HVGs_HVP.rds"))
  stopifnot(unname(tools::md5sum(f)) == md5_expected[[s]])
  o <- readRDS(f)
  for (m in c("RNA", "ATAC")) {
    asy <- paste0(m, "_Normal")
    cnt <- GetAssayData(o, assay = asy, layer = "counts"); dat <- GetAssayData(o, assay = asy, layer = "data")
    stopifnot(identical(dimnames(cnt), dimnames(dat)), all(cnt@x == round(cnt@x)))
    writeMM(cnt, file.path(out, sprintf("%s_%s_counts.mtx", s, m)))
    writeMM(dat, file.path(out, sprintf("%s_%s_data.mtx", s, m)))
    writeLines(rownames(cnt), file.path(out, sprintf("%s_%s_features.txt", s, m)))
    writeLines(colnames(cnt), file.path(out, sprintf("%s_%s_metacells.txt", s, m)))
    cat(s, asy, "features x metacells:", dim(cnt), "\n")
    if (m == "ATAC") peaks_all <- union(peaks_all, rownames(cnt))
  }
  # Skin's OWN stored per-sample statistics (the filtered assays RNA / ATAC, made by Skin calcHVGs.R / calcHVPs.R):
  # the kept features and their VST values, for an independent comparison (not made by the prep or by Cleo).
  for (m in c("RNA", "ATAC")) {
    h <- HVFInfo(o, assay = m, method = "vst")
    write.csv(data.frame(feature = rownames(h), variance_standardized = h$variance.standardized,
                         own_top = rownames(h) %in% VariableFeatures(o, assay = m)),
              file.path(out, sprintf("%s_%s_skin_stored_vst.csv", s, m)), row.names = FALSE)
  }
}
q <- do.call(rbind, strsplit(peaks_all, "-", fixed = TRUE))
bed <- data.frame(q[, 1], as.integer(q[, 2]), as.integer(q[, 3]), peaks_all)
bed <- bed[order(bed[[1]], bed[[2]], method = "radix"), ]
write.table(bed, file.path(out, "greta_peaks_skin_reading.bed"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
cat("GRETA peaks (BED, start = the number in the name, F-15):", nrow(bed), "\n")
