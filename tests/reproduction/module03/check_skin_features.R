# Skin reproduction of module 03: checks on the outputs of the REAL Cleo rules (run_skin_features.sh).
# Usage: Rscript check_skin_features.R <run output_dir> <export_dir> <cCRE .bed.gz> <245 selected_features.csv> <features_lib.R>
# Independent references (not made by Cleo): Skin's logged numbers (1,700 genes, cut 0.798; 6,229 top-10 % peaks,
# cut 0.71; 4,899 ELS peaks; the Skin analysis notes), Skin's own stored VST statistics
# (export step), and the 245-feature set. The expected NAME lists in expected/ were made by the prep's re-derivation
# from Skin's stored statistics (partly circular), so they are a secondary check.
suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })
a <- commandArgs(TRUE); out <- a[1]; ex <- a[2]; ccre <- a[3]; sel_csv <- a[4]; lib <- a[5]
cleo_fail <- function(code, detail = "") stop(code, ": ", detail)
source(lib)
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
n_fail <- 0
ok <- function(cond, msg) { cat(if (isTRUE(cond)) "PASS " else "FAIL ", msg, "\n"); if (!isTRUE(cond)) n_fail <<- n_fail + 1 }
R <- file.path(out, "results", "03_features")
num <- c("n_detected", "pct_detected", "mean", "variance", "variance_expected", "variance_standardized", "percentile")
skin_kept <- c(KerS1_RNA = 12970, KerS2_RNA = 13497, KerS1_ATAC = 62688, KerS2_ATAC = 64568)  # Skin objects (COMPARISON §2)

for (s in c("KerS1", "KerS2")) for (m in c("RNA", "ATAC")) {
  f <- file.path(R, "sample", s, sprintf("%s.%s_ranks.tsv", s, if (m == "RNA") "gene" else "peak"))
  t <- cleo_read_tsv(f, numeric_cols = num, logical_cols = c("passed_detection", "selected_in_sample"))
  ok(nrow(t) == c(RNA = 16384, ATAC = 65536)[[m]], sprintf("%s %s: universe = %d features (Skin's fixed set, review H1)", s, m, nrow(t)))
  k <- t[t$passed_detection, ]
  ok(nrow(k) == skin_kept[[paste(s, m, sep = "_")]], sprintf("%s %s: %d pass the >= 10 %% detection filter (Skin object: %d)", s, m, nrow(k), skin_kept[[paste(s, m, sep = "_")]]))
  ok(all(t$passed_detection == (t$n_detected >= 15)), sprintf("%s %s: kept <=> detected in >= 15 of 150 metacells (%d exactly at 15, kept)", s, m, sum(t$n_detected == 15)))
  st <- read.csv(file.path(ex, sprintf("%s_%s_skin_stored_vst.csv", s, m)), stringsAsFactors = FALSE)
  ok(setequal(k$feature, st$feature), sprintf("%s %s: kept features = Skin's filtered assay, name for name", s, m))
  d <- max(abs(k$variance_standardized[match(st$feature, k$feature)] - st$variance_standardized))
  ok(d < 1e-9, sprintf("%s %s: Cleo VST = Skin's stored standardised variance (max diff %.2g)", s, m, d))
}

g <- cleo_read_tsv(file.path(R, "global", "variable_genes.tsv"), numeric_cols = c("rank", "combined", "mean_pct"), logical_cols = "forced")
pool <- g$feature[!g$forced]
ok(length(pool) == 1700, sprintf("variable genes from ranking = %d (Skin: 1,700)", length(pool)))
ok(abs(min(g$combined[!g$forced]) - 0.798) < 5e-4, sprintf("lowest combined gene percentile = %.4f (Skin: 0.798)", min(g$combined[!g$forced])))
ok(identical(g$feature[g$forced], "TP63") && nrow(g) == 1701, "TP63 added by force_include only; 1,701 genes written")
ok(setequal(pool, readLines(gzfile(file.path(here, "expected", "expected_skin_hvg_pool_1700.txt.gz")))), "gene pool = expected list (prep re-derivation)")

pa <- cleo_read_tsv(file.path(R, "global", "peaks_ranking_all.tsv.gz"), numeric_cols = c("rank", "start0", "end", "combined", "mean_pct"),
                    logical_cols = c("selected_top", "selected_final", "has_ELS"))
top <- pa$feature[pa$selected_top]
ok(length(top) == 6229, sprintf("top 10 %% peaks across samples = %d (Skin log: 6,229)", length(top)))
ok(abs(min(pa$combined[pa$selected_top]) - 0.71) < 5e-3, sprintf("lowest combined peak percentile = %.4f (Skin notes: 0.71)", min(pa$combined[pa$selected_top])))
ok(setequal(top, readLines(gzfile(file.path(here, "expected", "expected_skin_top10pct_peaks_6229.txt.gz")))), "top-peak list = expected list (prep re-derivation)")
v <- cleo_read_tsv(file.path(R, "global", "variable_peaks.tsv"), numeric_cols = c("start0", "end"))
ok(nrow(v) == 4899, sprintf("ENCODE ELS peaks = %d (Skin log: 4,899)", nrow(v)))
ok(setequal(v$feature, readLines(gzfile(file.path(here, "expected", "expected_skin_els_4899.txt.gz")))), "ELS peak list = expected list (prep re-derivation)")

f <- read.csv(sel_csv, stringsAsFactors = FALSE)
enh <- f$feature[f$type == "Enhancer"]; genes <- f$feature[f$type != "Enhancer"]
ok(nrow(f) == 245 && length(enh) == 131 && length(genes) == 114, "245-feature set loaded (131 enhancers, 114 genes)")
ok(sum(enh %in% v$feature) == 131, sprintf("enhancers of the 245 set among Cleo's ELS peaks: %d / 131", sum(enh %in% v$feature)))
ok(sum(genes %in% pool) == 113 && !("TP63" %in% pool) && "TP63" %in% g$feature,
   sprintf("genes of the 245 set in the 1,700 pool: %d / 114; TP63 only via force_include", sum(genes %in% pool)))
ok(sum(genes %in% g$feature) == 114, "all 114 genes of the 245 set are in variable_genes.tsv")

# Scores vs Skin's own: Skin ranked its write.csv'd statistics (15 digits; UnionHVPs.R:33-38). Rebuild Skin's
# combined score from its stored statistics and compare. VST differs from Skin's in the 13th-14th digit (version /
# floating-point noise), which splits or merges some ties, so percentiles may differ slightly; what matters downstream
# is module 05's cut min_enhancer_score 0.8 (SKIN featureSelection.R:84): the same ELS peaks must pass it.
sp <- lapply(c("KerS1", "KerS2"), function(s) { st <- read.csv(file.path(ex, sprintf("%s_ATAC_skin_stored_vst.csv", s)), stringsAsFactors = FALSE)
  setNames(rank(st$variance_standardized, ties.method = "average") / nrow(st), st$feature) })
skin_comb <- pmin(ifelse(is.na(sp[[1]][pa$feature]), 0, sp[[1]][pa$feature]), ifelse(is.na(sp[[2]][pa$feature]), 0, sp[[2]][pa$feature]))
fin <- pa$selected_final
dmax <- max(abs(pa$combined[fin] - skin_comb[fin]))
ok(dmax < 1e-3, sprintf("ELS peaks: combined score vs Skin's own, max difference %.2g (< 0.001)", dmax))
ok(identical(pa$feature[fin & pa$combined >= 0.8], pa$feature[fin & skin_comb >= 0.8]),
   sprintf("ELS peaks with combined >= 0.8 (module 05 cut): %d, the same peaks as with Skin's scores (%d)", sum(fin & pa$combined >= 0.8), sum(fin & skin_comb >= 0.8)))
ok(all(pa$combined[match(enh, pa$feature)] >= 0.8), sprintf("all 131 enhancers of the 245 set score >= 0.8 (lowest %.5f; Skin %.5f)",
   min(pa$combined[match(enh, pa$feature)]), min(skin_comb[match(enh, pa$feature)])))

# the full cCRE file distinguishes the two coordinate readings.
cc <- cleo_read_ccres(ccre, "220dfa7f897a080ecb5bf7235c67cf89")   # manifest md5_unzipped
tp <- pa[pa$selected_top, c("feature", "chr", "start0", "end")]
n0 <- sum(cleo_ccre_overlap(tp, cc)$has_ELS)
tp1 <- tp; tp1$start0 <- tp1$start0 - 1
n1 <- sum(cleo_ccre_overlap(tp1, cc)$has_ELS)
ok(n0 == 4899 && n1 == 4900, sprintf("coordinate reading: start = GRETA number -> %d (Skin 4,899); start - 1 -> %d (expected 4,900)", n0, n1))

cat(if (n_fail == 0) "ALL SKIN CHECKS PASSED\n" else sprintf("%d CHECK(S) FAILED\n", n_fail))
quit(status = if (n_fail == 0) 0 else 1)
