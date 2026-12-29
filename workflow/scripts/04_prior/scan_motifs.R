# Rule prior_scan_motifs: JASPAR 2024 CORE (+ UNVALIDATED) motif scan of the variable ENCODE enhancer-like peaks.
# Module 04 port.
#
# Port of SKIN JASPARCOREPRED.R:45-178 + JASPARUNVALPRED.R:55-196 in one script (CORE first: the UNVALIDATED gene filter
# needs the CORE gene list). Scan universe = module 03's variable_peaks.tsv (as Skin's merged object), peaks in
# genomic order (chr1..22, X, Y, start, end). Per collection:
#   motifmatchr positions at p < prior.motifs.p_cutoff -> hit centre within +/- centre_window_bp of the peak centre ->
#   best score per (motif, peak) -> promiscuity cap (motifs on > max_peak_fraction of the peaks; ties: cap_ties, W403;
#   default summit_then_accessibility: hit distance to the peak centre, then mean accessibility
#   over all metacells of the run, then random with the seed)
#   -> motif name -> gene(s) (upper-cased, dimers split) -> one row per (TF gene, peak).
# UNVALIDATED: species filter, no dimers, genes with a CORE motif removed (JASPARUNVALPRED.R:75-93, 178-185).
# Peak coordinates: BED [start0, end) read as [start0 + 1, end]; prior.motifs.legacy_coordinates (Skin
# reproduction only) reads [start0, end] as Skin did (501 bp).
# Output: motif_hits.parquet (tf, peak, method, motif_ids, best_score).

log_path <- snakemake@log[[1]]
dir.create(dirname(log_path), recursive = TRUE, showWarnings = FALSE)
con <- file(log_path, open = "wt")
sink(con, split = TRUE); sink(con, type = "message")
on.exit({ try(sink(type = "message"), silent = TRUE); try(sink(), silent = TRUE); try(close(con), silent = TRUE) }, add = TRUE)

common <- file.path(snakemake@scriptdir, "..", "common")
source(file.path(common, "cleo_errors.R")); source(file.path(common, "cleo_log.R"))
source(file.path(snakemake@scriptdir, "..", "03_features", "features_lib.R"))
source(file.path(snakemake@scriptdir, "prior_lib.R")); source(file.path(common, "read_h5mu.R"))
cleo_log_start(snakemake)
seed <- as.integer(snakemake@params[["seed"]]); set.seed(seed)
suppressPackageStartupMessages({ library(GenomicRanges); library(data.table); library(TFBSTools); library(BSgenome.Hsapiens.UCSC.hg38) })

mo <- snakemake@params[["motifs"]]
p_cutoff <- as.numeric(mo[["p_cutoff"]]); centre_w <- as.numeric(mo[["centre_window_bp"]])
max_frac <- as.numeric(mo[["max_peak_fraction"]]); cap_ties <- as.character(mo[["cap_ties"]])
legacy_coord <- isTRUE(as.logical(mo[["legacy_coordinates"]]))
uv <- mo[["unvalidated"]]
if (snakemake@params[["organism"]] != "hg38") cleo_fail("E013", sprintf("the motif scan supports hg38 only (organism = %s)", snakemake@params[["organism"]]))
cat(sprintf("REPORT settings: p < %g | centre window +/- %g bp | cap %g of the peaks | cap ties: %s | coordinates: %s\n", p_cutoff, centre_w,
            max_frac, cap_ties, if (legacy_coord) "LEGACY (Skin reproduction: GRanges(start = BED start0), 501 bp)" else "BED (start0 + 1)"))
if (legacy_coord) cat("NOTE   prior.motifs.legacy_coordinates is TRUE: only for reproducing the Skin run\n")
if (cap_ties == "legacy_order") cat("NOTE   prior.motifs.cap_ties = legacy_order: ties at the cap are broken by genomic order (Skin reproduction; gives a chromosome bias)\n")
if (cap_ties == "keep_all") cat("NOTE   prior.motifs.cap_ties = keep_all: every peak tied at the cut is kept, so a capped motif can keep more than its 10 % of the peaks\n")

# ── peaks (variable ELS peaks of module 03), genomic order ──────────────────────────────────────────────────────
vp <- cleo_read_tsv(snakemake@input[["peaks"]], numeric_cols = c("start0", "end"))
if (!nrow(vp)) cleo_fail("E401", sprintf("%s lists no peaks", snakemake@input[["peaks"]]))
if (!all(c("feature", "chr", "start0", "end") %in% names(vp))) cleo_fail("E404", sprintf("%s needs the columns feature, chr, start0, end", snakemake@input[["peaks"]]))
vp <- vp[cleo_genomic_order(vp$chr, vp$start0, vp$end, vp$feature), ]
gr <- cleo_peak_granges(vp$chr, vp$start0, vp$end, legacy_coord)
cleo_log_count("variable peaks scanned (genomic order)", n = sprintf("%d (median width %g bp as read)", length(gr), stats::median(width(gr))))
wt <- table(width(gr))
if (length(wt) == 1) {
  cat(sprintf("REPORT all scanned peaks are %s bp wide: the peak centre is the summit for summit-centred peaks (ArchR: summit +/- 250 bp)\n", names(wt)))
} else cat(sprintf("NOTE   the scanned peaks are not fixed-width (%s): the hit distance is measured to each peak's MIDPOINT, which is not necessarily its summit\n",
                 paste(sprintf("%s bp x %d", names(wt), as.integer(wt))[order(-as.integer(wt))][seq_len(min(5, length(wt)))], collapse = ", ")))
access <- NULL
if (cap_ties == "summit_then_accessibility") {
  acc <- cleo_mean_accessibility(as.character(unlist(snakemake@input[["mc"]])), vp$feature)
  access <- acc$mean
  cleo_log_count("mean accessibility of the scanned peaks (log1p CP10k over all metacells, the cap's 2nd tie-break)",
                 n = sprintf("%d metacells | median %.4f | range %.4f - %.4f", acc$n_metacells, stats::median(access), min(access), max(access)))
}

scan_one <- function(pwm, label) {
  cat(sprintf("\n── %s: scanning %d peaks for %d motifs ──\n", label, length(gr), length(pwm)))
  s <- cleo_scan_motifs(pwm, gr, p_cutoff, centre_w, BSgenome.Hsapiens.UCSC.hg38)
  cleo_log_count(sprintf("%s raw motif hits", label), n = s$n_raw)
  half_w <- stats::median(width(gr)) / 2
  for (w in c(50, 100, 150, 200)) cat(sprintf("REPORT %s hits within +/-%3d bp of the peak centre: %5.1f%% (uniform ~%5.1f%%)\n", label, w,
                                            100 * mean(abs(s$offset) <= w), 100 * min(1, w / half_w)))
  cleo_log_count(sprintf("%s hits within +/- %g bp of the centre", label, centre_w), before = s$n_raw, after = s$n_centre)
  cap <- cleo_cap_motifs(s$df, length(gr), max_frac, cap_ties, vp$feature, seed, access)
  t <- cap$table
  if (nrow(t)) {
    t$name <- TFBSTools::name(pwm)[t$motif]
    t <- t[order(-t$n_hits), ]
    cat(sprintf("REPORT %s cap (%g x %d peaks = %d): %d motifs over it (cap_ties %s); per motif: n hits | cut score | n tied at the cut | resolved by summit distance | by accessibility | left to random | n kept\n",
                label, max_frac, length(gr), cap$n_keep, nrow(t), cap_ties))
    print(t[, c("motif", "name", "n_hits", "cut_score", "n_above_cut", "n_tied", "n_by_summit", "n_by_accessibility", "n_random", "n_kept", "cut_in_tie")], row.names = FALSE)
    cat(sprintf("REPORT %s capped motifs: %d | cut inside a score tie: %d | keep more than %d peaks: %d | effectively uncapped (all hits kept): %d\n",
                label, nrow(t), sum(t$cut_in_tie), cap$n_keep, sum(t$n_kept > cap$n_keep), sum(t$n_kept == t$n_hits)))
    tt <- t[t$cut_in_tie, ]
    cat(sprintf("REPORT %s tie totals over the %d motifs cut inside a tie: tied peaks %d | resolved by summit distance %d | by accessibility %d | left to random %d (in %d motifs) | places filled from ties %d\n",
                label, nrow(tt), sum(tt$n_tied), sum(tt$n_by_summit), sum(tt$n_by_accessibility), sum(tt$n_random), sum(tt$n_random > 0),
                sum(cap$n_keep - tt$n_above_cut)))
    for (i in which(t$cut_in_tie))
      cleo_warn("W403", sprintf("%s motif %s (%s): %d hits, cut score %.4f, %d peaks tied at the cut for %d remaining place(s); cap_ties = %s: %d resolved by summit distance, %d by accessibility, %d left to random; kept %d",
                                label, t$motif[i], t$name[i], t$n_hits[i], t$cut_score[i], t$n_tied[i], cap$n_keep - t$n_above_cut[i], cap_ties,
                                t$n_by_summit[i], t$n_by_accessibility[i], t$n_random[i], t$n_kept[i]))
  } else cat(sprintf("REPORT %s cap: no motif over %s peaks\n", label, format(cap$n_keep)))
  cap$df
}

# ── CORE ───────────────────────────────────────────────────────────────────────────────────────────────────────
core <- cleo_read_pwms(snakemake@input[["core"]], "JASPAR CORE", snakemake@params[["core_fingerprint"]])
core_nm <- TFBSTools::name(core)
cat(sprintf("REPORT JASPAR CORE PWMs: %d motifs | %d with non-upper-case (mouse-style) names | %d dimers\n",
            length(core), sum(core_nm != toupper(core_nm)), sum(grepl("::", core_nm, fixed = TRUE))))
core_df <- scan_one(core, "CORE")
core_genes <- unique(cleo_motif_genes(names(core), core_nm)$gene)
cleo_log_count("CORE motifs -> genes", n = sprintf("%d motifs map to %d genes", length(core), length(core_genes)))
ce <- cleo_motif_edges(core_df, names(core), core_nm, vp$feature, "JASPAR2024_CORE")
cleo_log_count("CORE TF -> peak edges | TFs", n = sprintf("%d | %d", nrow(ce), length(unique(ce$tf))))
edges <- list(ce)

# ── UNVALIDATED ────────────────────────────────────────────────────────────────────────────────────────────────
if (isTRUE(as.logical(uv[["use"]]))) {
  un <- cleo_read_pwms(snakemake@input[["unval"]], "JASPAR UNVALIDATED", snakemake@params[["unval_fingerprint"]])
  species <- as.character(unlist(uv[["species"]]))
  keep <- cleo_unval_keep(un, species, isTRUE(as.logical(uv[["keep_dimers"]])))
  cleo_log_count(sprintf("UNVALIDATED motifs after the species (%s) / dimer filters", paste(species, collapse = ", ")), before = length(un), after = sum(keep))
  un <- un[keep]
  if (length(un)) {
    un_df <- scan_one(un, "UNVALIDATED")
    drop <- if (isTRUE(as.logical(uv[["only_genes_without_core"]]))) core_genes else character(0)
    g_all <- unique(cleo_motif_genes(names(un), TFBSTools::name(un))$gene)
    cleo_log_count("UNVALIDATED genes with a CORE motif removed | kept", n = sprintf("%d | %d", length(intersect(g_all, drop)), length(setdiff(g_all, drop))))
    ue <- cleo_motif_edges(un_df, names(un), TFBSTools::name(un), vp$feature, "JASPAR2024_UNVALIDATED", drop_genes = drop)
    cleo_log_count("UNVALIDATED TF -> peak edges | genes", n = sprintf("%d | %d", nrow(ue), length(unique(ue$tf))))
    edges[[2]] <- ue
  }
} else cat("NOTE   prior.motifs.unvalidated.use is false: JASPAR UNVALIDATED not scanned\n")

out <- do.call(rbind, edges)
arrow::write_parquet(out, snakemake@output[[1]])
cleo_log_done(snakemake)
