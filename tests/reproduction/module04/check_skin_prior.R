# Checks of the module 04 Skin reproduction (run_skin_prior.sh): the outputs and logs of the REAL rules vs Skin.
# Expected numbers: the run log and the analysis notes of the original Skin analysis, as reproduced
# when the module was ported.
# The reference prior of the 245 analysis (Prior_Network_selected_features.rds, md5 3586e531...) is read ONLY in the
# final comparison (section 5). Statuses: PASS / FAIL / NOT REPRODUCED (input not on the laptop) / INFO.
# Usage: Rscript check_skin_prior.R <run_dir> <cleo_repo>
suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })
a <- commandArgs(TRUE); RUN <- a[1]; CLEO <- a[2]
O <- file.path(RUN, "output"); R4 <- file.path(O, "results/04_prior/global"); L4 <- file.path(O, "logs/04_prior/global")
cleo_fail <- function(code, detail = "") stop(paste0("CLEO-", code, " ", detail), call. = FALSE)
source(file.path(CLEO, "workflow/scripts/03_features/features_lib.R")); source(file.path(CLEO, "workflow/scripts/04_prior/prior_lib.R")); source(file.path(CLEO, "workflow/scripts/common/cleo_tables.R"))
# env CLEO_SKIN_INPUTS / CLEO_SKIN_PRIOR_REF (required; see run_skin_prior.sh)
W <- Sys.getenv("CLEO_SKIN_INPUTS"); if (!nzchar(W)) stop("set CLEO_SKIN_INPUTS")
REF <- Sys.getenv("CLEO_SKIN_PRIOR_REF"); if (!nzchar(REF)) stop("set CLEO_SKIN_PRIOR_REF")
res <- data.table(check = character(), ours = character(), expected = character(), status = character())
add <- function(check, ours, expected, status = NULL) {
  if (is.null(status)) status <- if (identical(as.character(ours), as.character(expected))) "PASS" else "FAIL"
  res <<- rbind(res, data.table(check = check, ours = as.character(ours), expected = as.character(expected), status = status))
  cat(sprintf("%-15s %s: ours %s | expected %s\n", status, check, ours, expected))
}
md5 <- function(f) unname(tools::md5sum(f))
logl <- function(rule) readLines(file.path(L4, paste0(rule, ".log")))
grab <- function(lines, pattern) { x <- grep(pattern, lines, value = TRUE, fixed = TRUE); if (!length(x)) NA_character_ else sub(".*: ", "", x[1]) }

# ── 0. inputs ──────────────────────────────────────────────────────────────────────────────────────────────────
add("md5 245 selected features", md5(file.path(W, "eg_diag/selected_features.csv")), "cb3f5af1a29a7d2c53572fc46b3f3c2f")
add("md5 keratinocyte PCHi-C high", md5(file.path(W, "High_confidence_pchic_ready.rds")), "3b83d77cca8956daf308f9bc08334e15")
add("md5 GeneHancer skin links + scores", md5(file.path(W, "skin_genehancer_links_with_scores.rds")), "ad31d51f9d11fc93c1b8bf867271ba03")
add("md5 reference prior (245)", md5(REF), "3586e5319a875d8f142640840451170d")
sf <- fread(file.path(W, "eg_diag/selected_features.csv")); feats <- sf$feature

# ── 1. builders ────────────────────────────────────────────────────────────────────────────────────────────────
pw <- readLines(file.path(RUN, "general_prior/build_jaspar_pwms.log"))
add("CORE PWM fingerprint (= NOTES §4 c)", sub('.*fingerprint "(.*)"', "\\1", grep("^JASPAR2024_CORE", pw, value = TRUE)), "872 MA0002.3 MA2341.1 -2343971.153570")
add("UNVALIDATED PWM fingerprint", sub('.*fingerprint "(.*)"', "\\1", grep("^JASPAR2024_UNVALIDATED", pw, value = TRUE)), "303 UN0110.2 UN0820.1 -1197723.160946")
gsum <- fread(list.files(file.path(RUN, "general_prior"), "summary.tsv$", full.names = TRUE)[1])
gv <- function(m) gsum[item == paste0("rows:", m), value]
add("general prior (builder): Genehancer rows", gv("Genehancer"), 66046)
add("general prior (builder): PCHi-C_high_confidence rows", gv("PCHi-C_high_confidence"), 246688)
add("general prior (builder): TSS±25kb rows", gv(TSS_LABEL), 86308)

# ── 2. the motif scan (logged numbers, the original Skin run log) ────────────────────────────────────────
sl <- logl("prior_scan_motifs")
add("scanned peaks (variable ELS, module 03)", sub(" .*", "", grab(sl, "variable peaks scanned")), 4899)
add("scan read 501 bp peaks (legacy_coordinates)", grepl("median width 501", grab(sl, "variable peaks scanned")), TRUE)
add("CORE PWMs | mouse-style names | dimers", gsub(".*: (\\d+) motifs \\| (\\d+) with.* \\| (\\d+) dimers", "\\1 \\2 \\3", grep("JASPAR CORE PWMs:", sl, value = TRUE)), "872 151 75")
add("CORE raw hits", grab(sl, "CORE raw motif hits"), 280626)
add("CORE hits kept by the centre filter", grab(sl, "CORE hits within +/- 150 bp of the centre"), "280626 -> 178667")
add("CORE motifs capped", sub(" .*", "", sub(".*CORE capped motifs: ", "", grep("CORE capped motifs:", sl, value = TRUE))), 70)
add("CORE motifs -> genes", grab(sl, "CORE motifs -> genes"), "872 motifs map to 748 genes")
add("CORE TF -> peak edges | TFs", grab(sl, "CORE TF -> peak edges"), "111811 | 745")
add("UNVALIDATED after species/dimer filters", grab(sl, "UNVALIDATED motifs after"), "303 -> 208")
add("UNVALIDATED raw hits", grab(sl, "UNVALIDATED raw motif hits"), 58150)
add("UNVALIDATED centre filter", grab(sl, "UNVALIDATED hits within +/- 150 bp of the centre"), "58150 -> 36711")
add("UNVALIDATED motifs capped", sub(" .*", "", sub(".*UNVALIDATED capped motifs: ", "", grep("UNVALIDATED capped motifs:", sl, value = TRUE))), 11)
add("UNVALIDATED genes with a CORE motif removed | kept", grab(sl, "UNVALIDATED genes with a CORE motif"), "6 | 195")
add("UNVALIDATED edges | genes", grab(sl, "UNVALIDATED TF -> peak edges"), "23930 | 195")
w403 <- unique(grep("Detail : (CORE|UNVALIDATED) motif", sl, value = TRUE))   # each warning is printed to stdout and stderr
add("W403 warnings (cut inside a tie): CORE | UNVALIDATED", paste(sum(grepl("Detail : CORE", w403)), sum(grepl("Detail : UNVALIDATED", w403))), "70 | report", "INFO")
add("every CORE capped motif's cut is in a tie (prep: 70 of 70)", sub(".*cut inside a score tie: (\\d+).*", "\\1", grep("CORE capped motifs:", sl, value = TRUE)), 70)
mh <- as.data.table(arrow::read_parquet(file.path(R4, "motif_hits.parquet")))
add("motif_hits.parquet rows CORE | UNVALIDATED", paste(sum(mh$method == "JASPAR2024_CORE"), sum(mh$method == "JASPAR2024_UNVALIDATED")), "111811 23930")

# ── 3. TSS layer (in-pipeline) + network ───────────────────────────────────────────────────────────────────────
tl <- logl("prior_tss_links")
add("TSS windows (RefSeq transcripts, standard chromosomes)", sub(" .*", "", grab(tl, "TSS +/- 25 kb windows")), 86308)
bl <- logl("prior_build_network")
add("general prior TSS±25kb rows dropped (in-pipeline layer on)", sub(".*enabled: (\\d+) .*", "\\1", grep("prior.tss_layer.enabled:", bl, value = TRUE)), 86308)
dat <- cleo_read_prior_tsv(file.path(R4, "prior_network.data.tsv.gz"))
exp_counts <- c(JASPAR2024_CORE = 7467, Genehancer = 400, `PCHi-C_high_confidence` = 841, JASPAR2024_UNVALIDATED = 434)
exp_counts[TSS_LABEL] <- 542
for (m in names(exp_counts)) add(sprintf("experiment level (1,701 genes x 4,899 peaks): %s rows", m), sum(dat$method == m), exp_counts[[m]])
add("experiment level: ChIP-Atlas rows", "not rebuilt", 4878, "NOT REPRODUCED")
# (v0.1.0: the peak catalogue check is gone with rule prior_build_peak_catalogue, which only fed the variant module)
add("experiment level: no other method", paste(sort(setdiff(unique(dat$method), names(exp_counts))), collapse = ","), "")

# ── 4. TFs ─────────────────────────────────────────────────────────────────────────────────────────────────────
tfs <- cleo_read_tsv(file.path(R4, "tfs.tsv"))
ref_tfs <- sort(sf[type == "TF", feature], method = "radix")
add("TF list = the 71 TFs of the 245 features", sprintf("%d (missing %s; extra %s)", nrow(tfs), paste(setdiff(ref_tfs, tfs$feature), collapse = ","),
                                                         paste(setdiff(tfs$feature, ref_tfs), collapse = ",")), "71 (missing ; extra )")
add("GRHL3 only via extra_tfs", paste(tfs[tfs$feature == "GRHL3", c("has_core_motif", "extra")], collapse = " "), "FALSE TRUE")
sel <- cleo_read_tsv(file.path(R4, "tf_selection.tsv"))
add("variable genes that are Lambert TFs (prep: 102 of 1,701)", nrow(sel), 102)
add("no W402 (GRHL3 is a Lambert TF and a variable gene)", sum(grepl("[CLEO-W402]", logl("prior_identify_tfs"), fixed = TRUE)), 0)

# ── 5. THE 245 PRIOR, ROW FOR ROW (the only place the reference is read) ───────────────────────────────────────
pr <- dat[node_1 %in% feats & node_2 %in% feats & node_1 != node_2]          # module 05's restriction (prunePriorNetwork.R:39-40)
ref_raw <- as.data.table(readRDS(REF))
ref <- unique(ref_raw[, .(node_1 = as.character(node_1), node_2 = as.character(node_2), method = as.character(method))])
add("reference rows", nrow(ref_raw), 439)
for (m in sort(unique(c(ref$method, pr$method)), method = "radix")) {
  o <- pr[method == m]; r <- ref[method == m]
  if (m == "ChIP-Atlas") { add("245 features: ChIP-Atlas rows", "not rebuilt", nrow(r), "NOT REPRODUCED"); next }
  miss <- fsetdiff(r, o); extra <- fsetdiff(o, r)
  add(sprintf("245 features: %s rows (ours/ref, missing, extra)", m), sprintf("%d/%d, %d, %d", nrow(o), nrow(r), nrow(miss), nrow(extra)),
      sprintf("%d/%d, 0, 0", nrow(r), nrow(r)))
}
add("245 features: PCHi-C intermediate (reference has none; tier not rebuilt)", "not rebuilt", 0, "NOT REPRODUCED")
up <- function(d) unique(d[, .(a = pmin(node_1, node_2), b = pmax(node_1, node_2))])
add("unique pairs without ChIP-Atlas: ours vs reference", nrow(up(pr)), nrow(up(ref[method != "ChIP-Atlas"])))
add("unique pairs (all sources) in the reference", nrow(up(ref)), 415)
# the same TSS rows with the in-pipeline step OFF (the general prior's own TSS rows mapped by prior_build_network's code)
gp <- cleo_read_general_prior(list.files(file.path(RUN, "general_prior"), "\\.parquet$", full.names = TRUE)[1])
bed <- cleo_read_peak_bed(yaml::read_yaml(file.path(RUN, "config/config.yaml"))$peaks$user_bed)
off <- cleo_map_regions(gp[method == TSS_LABEL], bed)[node_1 %in% feats & node_2 %in% feats]
add("245 features: TSS±25kb with tss_layer off (parquet rows, same mapping)", sprintf("%d, %d, %d", nrow(off), nrow(fsetdiff(ref[method == TSS_LABEL], off)),
    nrow(fsetdiff(off, ref[method == TSS_LABEL]))), "30, 0, 0")

fwrite(res, file.path(RUN, "check_skin_prior.tsv"), sep = "\t")
cat(sprintf("\nSUMMARY: %d PASS, %d FAIL, %d NOT REPRODUCED, %d INFO\n", sum(res$status == "PASS"), sum(res$status == "FAIL"),
            sum(res$status == "NOT REPRODUCED"), sum(res$status == "INFO")))
if (any(res$status == "FAIL")) quit(status = 1)
cat("ALL SKIN PRIOR CHECKS PASSED (ChIP-Atlas / PCHi-C intermediate: NOT REPRODUCED, cluster files needed)\n")
