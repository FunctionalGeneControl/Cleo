# Checks a run_skin_selection.sh run against the 245-feature REFERENCE (the Skin analysis inputs' eg_diag folder),
# with the expected values of the port (reproduce_skin_features_245.R).
# Usage: Rscript check_skin_selection.R <run dir> <eg_diag dir>   -> prints a table, writes <run dir>/check_skin_selection.tsv
# The reference files are read only here, after the pipeline ran. The matrices are compared with the PIPELINE's own feature
# list and by NAME. GeneHancer: counts only.
suppressPackageStartupMessages({ library(data.table); library(arrow) })
a <- commandArgs(TRUE); RUN <- a[1]; REF <- a[2]
R <- file.path(RUN, "output", "results", "05_cleo")
res <- list(); add <- function(item, ok, detail) {
  st <- if (is.na(ok)) "INFO" else if (isTRUE(ok)) "PASS" else "FAIL"
  res[[length(res) + 1]] <<- data.table(item = item, status = st, detail = detail); cat(sprintf("%-6s %-62s %s\n", st, item, detail))
}
F <- fread(file.path(R, "global/features/selected_features.tsv"), na.strings = c("", "NA"))
P <- fread(file.path(R, "global/features/enhancer_gene_pairs.tsv"))
csv <- file.path(RUN, "selected_features_2col.csv"); fwrite(F[, .(feature, type)], csv)
md5 <- unname(tools::md5sum(csv)); ref_md5 <- unname(tools::md5sum(file.path(REF, "selected_features.csv")))
add("selected_features (feature, type) csv byte-identical to the reference", md5 == "cb3f5af1a29a7d2c53572fc46b3f3c2f" && md5 == ref_md5,
    sprintf("md5 %s (reference %s)", md5, ref_md5))
ref <- fread(file.path(REF, "selected_features.csv")); refp <- fread(file.path(REF, "selected_gene_enhancer_pairs.csv"))
for (ty in c("TF", "HVG", "Enhancer")) add(sprintf("245 set: %s", ty), setequal(F[type == ty]$feature, ref[type == ty]$feature),
                                          sprintf("%d / reference %d", sum(F$type == ty), sum(ref$type == ty)))
add("order identical (= matrix column order)", identical(F$feature, ref$feature), "row for row")
kp <- function(d) paste(d$gene, d$peak)
add("141 selected pairs (gene, peak) = reference", nrow(P) == 141 && setequal(kp(P), kp(refp)), sprintf("%d pairs", nrow(P)))
mp <- merge(P, refp, by = c("gene", "peak"), suffixes = c("", ".ref"))
add("pair distances (BED midpoint vs Skin's start0 reading)", NA, sprintf("max |diff| %g bp (FS-6: <= 1 expected)", max(abs(mp$dist - mp$dist.ref))))
add("pair support PCHi-C high / TSS±25kb / GeneHancer (counts)", sum(P$pchic_high) == 40 && sum(P$tss25) == 30 && sum(P$genehancer) == 18,
    sprintf("%d / %d / %d (Skin log 40 / 30 / 18)", sum(P$pchic_high), sum(P$tss25), sum(P$genehancer)))
lg <- readLines(file.path(RUN, "output/logs/05_cleo/global/cleo_select_features.log"))
add("log: distal filter removes 1,276 of 4,899 (3,623 kept)", any(grepl("1276 of 4899 variable ELS peaks removed, 3623 kept", lg)), "")
add("log: 1,123 candidate pairs over 695 genes", any(grepl(": 1123 of .*695 genes", lg)), "")
add("log: budget reached at 82 targets (39 TF + 43 non-TF)", any(grepl("targets: 82 \\(39 TF \\+ 43 non-TF, 0 forced\\) \\| stop: budget .* at 82 targets", lg)), "")
for (s in c("KerS1", "KerS2")) {
  m <- as.data.frame(read_parquet(file.path(R, "sample", s, paste0(s, ".feature_matrix.parquet"))))
  Z <- as.matrix(m[, -1]); rownames(Z) <- m$metacell
  refm <- as.matrix(read.csv(file.path(REF, paste0(s, "_centred_matrix.csv")), row.names = 1, check.names = FALSE))
  same <- identical(colnames(Z), F$feature) && setequal(rownames(Z), rownames(refm)) && setequal(colnames(Z), colnames(refm))
  d <- if (same) max(abs(Z[rownames(refm), colnames(refm)] - refm)) else NA
  add(sprintf("%s matrix = reference (by name; float64 fixture)", s), same && d < 1e-10,
      sprintf("%d x %d | columns = pipeline feature list: %s | max |diff| %.2e", nrow(Z), ncol(Z), identical(colnames(Z), F$feature), d))
}
tab <- rbindlist(res); fwrite(tab, file.path(RUN, "check_skin_selection.tsv"), sep = "\t")
cat(sprintf("\nSUMMARY: %d PASS, %d FAIL, %d INFO\n", sum(tab$status == "PASS"), sum(tab$status == "FAIL"), sum(tab$status == "INFO")))
