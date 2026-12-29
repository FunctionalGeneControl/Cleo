# Feature selection of module 05 (rule cleo_select_features), as one function so the rule and the tests run the SAME code.
# Port of Skin featureSelection.R:83-203 (md5 455cb624d403f4ab324a80ce3850d5d5). Skin = reference.
# Line numbers "(:N)" refer to Skin featureSelection.R.:
#   *  peaks read as BED (chr, start0, end -> start0 + 1 .. end); Skin parsed "chr-start-end" names with start = start0
#           (the prep's variant: identical 245, identical order). Names are never parsed (real names are chr_start_end).
#   *  TSSs from the frozen table tss_annotation_hg38 (TxDb knownGene 3.22 + org.Hs.eg.db 3.22, builder
#           builders/build_tss_annotation.R) instead of loading TxDb / org.Hs.eg.db at run time (:91-97).
#   *  min_enhancer_score is a config key (default 0; Skin 0.8, :117); the score distribution is logged; 0 candidate
#           pairs stops the run (E412) instead of a silent TF-only set.
#   *  forced non-TF genes (features.force_include, e.g. INS) are admitted FIRST, before the TF targets,
#           with all their candidate enhancers, never stopped by the budget loop, and they count toward n_targets and the
#           budget; only forced genes that ALONE exceed the budget stop the run (E412). A forced gene without a candidate
#           enhancer stays a gene feature (NOTE). Skin only CHECKED required features (:193-194); TP63 (a TF) is unchanged.
#   *  min_tss_dist_bp, tf_target_mode, exclude_targets are config keys (Skin rule defaults 2000 / all_first / []);
#           k_enh = Inf and score_round = 2 stay fixed (they only ORDER a target's enhancers).
#   *  Skin's "> 0 in every donor" check (:196-203) over ALL samples: E411 names the feature and the sample.
#   * ties: genes by score with a stable sort (variable_genes.tsv order, as Skin); a target's enhancers by
#     (-round(score, 2), -support, distance, peak name in C order). The last key is new (Skin had none; 0 ties on Skin).
# Needs library(data.table) + library(GenomicRanges) attached and cleo_fail() (common/cleo_errors.R).

PRIOR_SUPPORT <- c(pchic_high = "PCHi-C_high_confidence", pchic_int = "PCHi-C_intermediate_confidence",
                   genehancer = "Genehancer", tss25 = "TSS±25kb")    # Skin's labels (:120-129)

cleo_tss_granges <- function(tss_tab) {
  # all transcript TSSs (gene may be NA) in file order; tss_all = unique positions (strand kept, as Skin's granges())
  g <- GenomicRanges::GRanges(tss_tab$chr, IRanges::IRanges(as.integer(tss_tab$tss), width = 1L), strand = tss_tab$strand)
  g$gene <- tss_tab$gene
  list(tss0 = g, tss_all = unique(granges(g)))
}

# The distal rule (Skin :106-111): TRUE = the peak midpoint `mid` (width-1 GRanges) lies within min_tss_dist bp
# of any TSS in tss_all (cleo_tss_granges()$tss_all; overlapsAny maxgap, unstranded); min_tss_dist <= 0 = off (all
# FALSE). ONE helper, used by cleo_select below.
cleo_near_tss <- function(mid, tss_all, min_tss_dist) {
  if (min_tss_dist <= 0) return(rep(FALSE, length(mid)))
  overlapsAny(mid, tss_all, maxgap = min_tss_dist, ignore.strand = TRUE)
}

cleo_select <- function(genes, peaks, tfs, pn, tss_tab, samples, window = 250000, n_targets = 100, min_score = 0,
                        max_features = 250, force_include = character(0), min_tss_dist = 2000,
                        tf_target_mode = "all_first", exclude_targets = character(0), k_enh = Inf, score_round = 2L,
                        say = function(...) cat(...)) {
  hvgs <- genes$feature; els <- peaks$feature
  gene_score <- setNames(genes$combined, genes$feature)                                          # :83
  peak_score <- setNames(peaks$combined, peaks$feature)                                          # :84
  miss_tf <- setdiff(tfs, hvgs)                                                                  # :86
  if (length(miss_tf)) cleo_fail("E901", sprintf("%d TFs of tfs.tsv are not variable genes (e.g. %s): module 04 must come from the same module 03 run",
                                                 length(miss_tf), paste(head(miss_tf, 3), collapse = ", ")))
  if (!tf_target_mode %in% c("none", "ranked", "all_first")) cleo_fail("E901", paste("unknown tf_target_mode", tf_target_mode))
  pct_cols <- paste0("pct_", samples)
  for (d in list(list(genes, "variable_genes.tsv"), list(peaks, "variable_peaks.tsv"))) {
    miss <- setdiff(pct_cols, names(d[[1]]))
    if (length(miss)) cleo_fail("E404", sprintf("%s has no column(s) %s: module 03 was run on other samples than this run's metadata",
                                                d[[2]], paste(miss, collapse = ", ")))
  }
  forced <- unique(as.character(unlist(force_include)))
  miss_f <- setdiff(forced, hvgs)
  if (length(miss_f)) cleo_fail("E403", sprintf("forced gene(s) %s are not in variable_genes.tsv: rerun module 03 with the same features.force_include",
                                                paste(miss_f, collapse = ", ")))

  # ---- TSSs (:91-97) and peaks as BED ------------------------------------------------------------------------
  tg <- cleo_tss_granges(tss_tab)
  tss <- unique(tg$tss0[!is.na(tg$tss0$gene) & tg$tss0$gene %in% hvgs])                         # :97 (first gene wins)
  enh_gr  <- GenomicRanges::GRanges(peaks$chr, IRanges::IRanges(as.integer(peaks$start0) + 1L, as.integer(peaks$end)), peak = els)
  enh_mid <- resize(enh_gr, width = 1, fix = "center")
  n_near <- 0L
  if (min_tss_dist > 0) {                                                                        # :106-111
    near <- cleo_near_tss(enh_mid, tg$tss_all, min_tss_dist)
    n_near <- sum(near); enh_gr <- enh_gr[!near]; enh_mid <- enh_mid[!near]
  }
  say(sprintf("COUNT  distal filter (enhancer midpoint within %d bp of any knownGene TSS): %d of %d variable ELS peaks removed, %d kept\n",
              as.integer(min_tss_dist), n_near, length(els), length(enh_gr)))
  h <- findOverlaps(enh_mid, tss, maxgap = window)                                 # :112-117
  pairs <- data.table::data.table(peak = enh_gr$peak[queryHits(h)], gene = tss$gene[subjectHits(h)],
                                  dist = abs(start(enh_mid)[queryHits(h)] -
                                               start(tss)[subjectHits(h)]))
  pairs <- pairs[, .(dist = min(dist)), by = .(peak, gene)]
  # maxgap = window also accepts midpoint-TSS distance window + 1 (gap = distance - 1 for width-1
  # ranges); keep dist <= window, as the dist_window check below requires (Skin had the same gap; 0 such pairs on Skin)
  n_over <- sum(pairs$dist > window); pairs <- pairs[dist <= window]
  if (n_over) say(sprintf("NOTE   %d enhancer-gene pair(s) at window + 1 bp removed (distance must be <= %d bp)\n", n_over, as.integer(window)))
  pairs[, peak_score := unname(peak_score[peak])]
  # log: the score distribution of the candidate pairs' enhancers, and how many pass the cut
  qs <- if (nrow(pairs)) stats::quantile(unique(pairs[, .(peak, peak_score)])$peak_score, c(0, .1, .25, .5, .75, .9, 1)) else rep(NA, 7)
  say(sprintf("INFO   enhancer scores (combined, module 03) of the %d distal peaks within %d bp of a variable gene: min %.3f | 10%% %.3f | 25%% %.3f | median %.3f | 75%% %.3f | 90%% %.3f | max %.3f\n",
              data.table::uniqueN(pairs$peak), as.integer(window), qs[1], qs[2], qs[3], qs[4], qs[5], qs[6], qs[7]))
  n_before <- nrow(pairs)
  pairs <- pairs[peak_score >= min_score]
  say(sprintf("COUNT  candidate pairs with enhancer score >= min_enhancer_score %g: %d of %d (%.1f %%), %d peaks, %d genes\n",
              min_score, nrow(pairs), n_before, if (n_before) 100 * nrow(pairs) / n_before else 0,
              data.table::uniqueN(pairs$peak), data.table::uniqueN(pairs$gene)))
  if (!nrow(pairs)) cleo_fail("E412", sprintf("0 candidate enhancer-gene pairs (%d before the score cut %g; %d distal variable ELS peaks; window %d bp)",
                                              n_before, min_score, length(enh_gr), as.integer(window)))

  # ---- prior support flags: ORDER only (:120-129) -----------------------------------------------------------------
  key <- function(a, b) paste(pmin(a, b), pmax(a, b), sep = "|")
  pn <- data.table::copy(data.table::as.data.table(pn)); pn[, k := key(node_1, node_2)]
  sup <- pn[, .(pchic_high = any(method == PRIOR_SUPPORT[["pchic_high"]]), pchic_int = any(method == PRIOR_SUPPORT[["pchic_int"]]),
                genehancer = any(method == PRIOR_SUPPORT[["genehancer"]]), tss25 = any(method == PRIOR_SUPPORT[["tss25"]])), by = k]
  pairs[, k := key(peak, gene)]
  pairs <- merge(pairs, sup, by = "k", all.x = TRUE)
  for (v in names(PRIOR_SUPPORT)) pairs[is.na(get(v)), (v) := FALSE]
  pairs[, support := 3L * pchic_high + 2L * pchic_int + 1L * genehancer]
  ord_pairs <- function(p) p[order(-round(peak_score, score_round), -support, dist, peak, method = "radix")][seq_len(min(k_enh, .N))]

  # ---- candidate targets (:134-138) --------------------------------------------------------------------------------
  cand <- setdiff(hvgs, exclude_targets)
  if (tf_target_mode == "none") cand <- setdiff(cand, tfs)
  cand <- intersect(cand, unique(pairs$gene))
  cand <- cand[order(-gene_score[cand])]                                                         # stable (radix)
  if (tf_target_mode == "all_first") cand <- c(intersect(cand, tfs), setdiff(cand, tfs))
  say(sprintf("COUNT  candidate target genes: %d (%d TFs) | tf_target_mode %s | excluded targets %d\n", length(cand),
              sum(cand %in% tfs), tf_target_mode, length(intersect(exclude_targets, hvgs))))

  # ---- forced non-TF genes FIRST, always admitted ------------------------------------------------------------
  forced_ntf <- setdiff(forced, tfs)
  forced_tgt <- intersect(forced_ntf, cand)            # with >= 1 candidate enhancer (and not excluded)
  forced_only <- setdiff(forced_ntf, forced_tgt)       # kept as gene features without enhancers
  sel_targets <- character(0); sel_pairs <- pairs[0]
  for (g in forced_tgt) { sel_targets <- c(sel_targets, g); sel_pairs <- rbind(sel_pairs, ord_pairs(pairs[gene == g])) }
  for (g in forced_only) say(sprintf("NOTE   forced gene %s has no candidate enhancer (or is in exclude_targets): kept as a gene feature without enhancers\n", g))
  for (g in forced_tgt) say(sprintf("INFO   forced gene %s admitted first as a target with %d enhancer(s)\n", g, sum(sel_pairs$gene == g)))
  n_forced_feat <- length(tfs) + length(forced_ntf) + data.table::uniqueN(sel_pairs$peak)
  if (n_forced_feat > max_features || length(forced_tgt) > n_targets)
    cleo_fail("E412", sprintf("the forced genes alone exceed the budget: %d TFs + %d forced genes + %d of their enhancers = %d > max_features %d (or %d forced targets > n_targets %d)",
                              length(tfs), length(forced_ntf), data.table::uniqueN(sel_pairs$peak), n_forced_feat,
                              as.integer(max_features), length(forced_tgt), as.integer(n_targets)))

  # ---- budget loop (:144-154): a STOP, not a skip ------------------------------------------------------------------
  budget_at <- NA_integer_; stop_reason <- "candidates exhausted"
  for (g in setdiff(cand, forced_tgt)) {
    is_tf <- g %in% tfs
    if (!is_tf && sum(!sel_targets %in% tfs) >= n_targets) { stop_reason <- sprintf("n_targets %d non-TF targets reached", as.integer(n_targets)); break }
    p <- ord_pairs(pairs[gene == g])
    new_enh <- setdiff(p$peak, sel_pairs$peak)
    n_feat <- length(tfs) + sum(!sel_targets %in% tfs) + length(forced_only) + (!is_tf) + length(unique(c(sel_pairs$peak, new_enh)))
    if (n_feat > max_features) { budget_at <- length(sel_targets); stop_reason <- sprintf("budget max_features %d reached", as.integer(max_features)); break }
    sel_targets <- c(sel_targets, g); sel_pairs <- rbind(sel_pairs, p)
  }
  sel_enh <- unique(sel_pairs$peak)                                                              # :155-158
  tf_targets <- intersect(sel_targets, tfs); hvg_targets <- setdiff(sel_targets, tfs)
  if (!length(sel_targets)) cleo_fail("E412", "0 target genes selected (no candidate fits the budget)")
  say(sprintf("COUNT  targets: %d (%d TF + %d non-TF, %d forced) | stop: %s%s\n", length(sel_targets), length(tf_targets),
              length(hvg_targets), length(forced_tgt), stop_reason,
              if (is.na(budget_at)) "" else sprintf(" at %d targets", budget_at)))
  feats <- c(tfs, hvg_targets, forced_only, sel_enh)
  type  <- c(rep("TF", length(tfs)), rep("HVG", length(hvg_targets) + length(forced_only)), rep("Enhancer", length(sel_enh)))

  # ---- checks (:188-203) as coded errors ---------------------------------------------------------------------------
  chk <- c(no_duplicates = !anyDuplicated(feats), budget = length(feats) <= max_features, enh_in_els = all(sel_enh %in% els),
           targets_in_hvgs = all(sel_targets %in% hvgs), dist_window = all(sel_pairs$dist <= window),
           enh_score = all(peak_score[sel_enh] >= min_score), distal = min_tss_dist == 0 || all(sel_pairs$dist > min_tss_dist),
           forced_in = all(forced %in% feats), exclude = !any(exclude_targets %in% sel_targets),
           tf_mode = tf_target_mode != "none" || !any(tfs %in% sel_targets))
  if (!all(chk)) cleo_fail("E901", paste("selection sanity check failed:", paste(names(chk)[!chk], collapse = ", ")))
  ftab <- rbind(genes[feature %in% feats[type != "Enhancer"], c("feature", pct_cols), with = FALSE],
                peaks[feature %in% sel_enh, c("feature", pct_cols), with = FALSE])
  z <- which(as.matrix(ftab[, ..pct_cols]) <= 0, arr.ind = TRUE)
  if (nrow(z)) cleo_fail("E411", sprintf("%d selected feature(s) not detected in every sample, e.g. %s", length(unique(z[, 1])),
                                         paste(head(sprintf("%s in %s", ftab$feature[z[, 1]], samples[z[, 2]]), 5), collapse = "; ")))

  # ---- tables --------------------------------------------------------------------------------------------------------
  pc <- peaks[match(feats, feature)]
  sel <- data.table::data.table(feature = feats, type = type, order = seq_along(feats),
                                is_target = feats %in% sel_targets, forced = feats %in% forced,
                                combined = ifelse(type == "Enhancer", peak_score[feats], gene_score[feats]),
                                n_enhancers = ifelse(type == "Enhancer", NA_integer_, sapply(feats, function(f) sum(sel_pairs$gene == f))),
                                n_targets = ifelse(type == "Enhancer", sapply(feats, function(f) sum(sel_pairs$peak == f)), NA_integer_),
                                chr = pc$chr, start0 = pc$start0, end = pc$end)
  sel_pairs[, gene_is_tf := gene %in% tfs]
  out_cols <- c("gene", "gene_is_tf", "peak", "dist", "peak_score", names(PRIOR_SUPPORT), "support")
  pairs[, `:=`(gene_is_tf = gene %in% tfs, selected = paste(gene, peak) %in% paste(sel_pairs$gene, sel_pairs$peak))]
  list(features = sel, pairs = sel_pairs[, ..out_cols], candidates = pairs[order(gene, peak, method = "radix"), c(out_cols, "selected"), with = FALSE],
       n_near = n_near, n_kept = length(enh_gr), cand = cand, tf_targets = tf_targets, hvg_targets = hvg_targets,
       forced_targets = forced_tgt, forced_only = forced_only, sel_enh = sel_enh, budget_at = budget_at, n_tss_genes = length(tss))
}
