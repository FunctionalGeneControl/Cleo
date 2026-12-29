# Module 04 (prior): the functions shared by the five prior_* scripts (and the unit tests).
# Port of the Skin prior code behind the 245-feature analysis (Skin = reference), the Skin workflow's
# scripts/prior_construction/ (= SKIN/ below):
#   motif scan      SKIN prior_network/JASPARCOREPRED.R:82-178, JASPARUNVALPRED.R:55-196
#   general prior   SKIN prior_network/prepValr.R:33-47, prepRP.R:21-29, valr_pn.R:41, cleanvalr.R:26-63
#   network         SKIN prior_network/CreatePriorNet.R:46, 84-114
#   TF list         SKIN prune_prior_network/identifyTFs.R:30-68
# (one key prior.motifs.cap_ties).
# Needs features_lib.R (module 03) sourced first: cleo_read_tsv, cleo_write_tsv, cleo_read_ccres, cleo_c_rank.

# GeneHancer (LifeMap licence): Cleo never ships or downloads it; a user-supplied layer is used only when the
# user puts it in their general prior. Messages never print GeneHancer rows (counts only).
cleo_is_genehancer <- function(method) grepl("genehancer", method, ignore.case = TRUE)
REGION_RE <- "^chr[[:alnum:]_]+-[0-9]+-[0-9]+$"   # general-prior region IDs "chr-start-end" (builder check_ids)
STD_CHROMS <- paste0("chr", c(1:22, "X", "Y"))
TSS_LABEL <- "TSS\u00b125kb"   # "TSS±25kb", written as an escape so it is UTF-8 in every locale (exact label)

# ── Peaks ─────────────────────────────────────────────────────────────────────────────────────────────────────────
# Peak-set BED by name (column 4), as combine_peaks.R:45-54: E404 without names or with duplicated names.
cleo_read_peak_bed <- function(path) {
  bed <- data.table::fread(path, header = FALSE, sep = "\t", colClasses = list(character = c(1, 4)), showProgress = FALSE)
  if (ncol(bed) < 4)
    cleo_fail("E404", sprintf("%s has %d columns: a 4th column with the peak names used in the metacell objects is needed", path, ncol(bed)))
  bed <- data.frame(chr = bed[[1]], start0 = as.numeric(bed[[2]]), end = as.numeric(bed[[3]]), name = as.character(bed[[4]]),
                    stringsAsFactors = FALSE)
  if (anyDuplicated(bed$name)) cleo_fail("E404", sprintf("%s: duplicated peak names, e.g. %s", path, bed$name[anyDuplicated(bed$name)]))
  bed
}

# Genomic order: chr1..chr22, chrX, chrY, then any other chromosome (C-locale), then start, end, name. Skin's
# scanned object was in this order (the reproduction matches only in this order; prep RESULTS.txt 4a).
cleo_genomic_order <- function(chr, start0, end, name) {
  r <- match(chr, STD_CHROMS)
  other <- sort(unique(chr[is.na(r)]), method = "radix")
  r[is.na(r)] <- length(STD_CHROMS) + match(chr[is.na(r)], other)
  order(r, start0, end, cleo_c_rank(name))
}

# Peak coordinates for the motif scan. BED [start0, end) is the 1-based [start0 + 1, end] (500 bp for a GRETA
# peak). legacy = Skin's reading GRanges(start = the BED start0) (501 bp; Skin reproduction only).
cleo_peak_granges <- function(chr, start0, end, legacy_coordinates = FALSE) {
  GenomicRanges::GRanges(chr, IRanges::IRanges(start0 + if (isTRUE(legacy_coordinates)) 0 else 1, end))
}

# ── JASPAR PWMs ───────────────────────────────────────────────────────────────────────────────────────────────────
# Content fingerprint: number of motifs, first and last ID, and sum over the sorted IDs of sum(x * position) of each
# matrix (the same value can be computed on any machine, so two copies can be compared). Independent of the R
# serialisation, unlike the md5 of the .rds.
cleo_pwm_fingerprint <- function(pwm) {
  ids <- sort(names(pwm), method = "radix")
  s <- sum(vapply(ids, function(i) { x <- TFBSTools::Matrix(pwm[[i]]); sum(x * seq_along(x)) }, numeric(1)))
  sprintf("%d %s %s %.6f", length(pwm), ids[1], ids[length(ids)], s)
}

# Read + check a PWM file (SKIN JASPARCOREPRED.R:50-57): PWMatrixList/PFMatrixList, unique keys, no NA names. E406.
# expected_fingerprint: from resources/manifest.yaml ("TODO" or NULL = not checked, logged only).
cleo_read_pwms <- function(path, what, expected_fingerprint = NULL) {
  if (!file.exists(path) || file.info(path)$size == 0)
    cleo_fail("E406", sprintf("%s (%s) is missing or empty. Build it with workflow/scripts/04_prior/builders/build_jaspar_pwms.R and copy it into resources.cache_dir", path, what))
  pwm <- tryCatch(readRDS(path), error = function(e) cleo_fail("E406", sprintf("%s (%s) cannot be read: %s", path, what, conditionMessage(e))))
  if (!(inherits(pwm, "PWMatrixList") || inherits(pwm, "PFMatrixList")))
    cleo_fail("E406", sprintf("%s (%s) is a %s, not a TFBSTools PWMatrixList / PFMatrixList", path, what, class(pwm)[1]))
  if (length(pwm) == 0) cleo_fail("E406", sprintf("%s (%s) holds no motifs", path, what))
  if (is.null(names(pwm)) || anyDuplicated(names(pwm))) names(pwm) <- TFBSTools::ID(pwm)   # SKIN :52-54
  if (anyDuplicated(names(pwm))) cleo_fail("E406", sprintf("%s (%s): duplicated motif IDs, e.g. %s", path, what, names(pwm)[anyDuplicated(names(pwm))]))
  nm <- TFBSTools::name(pwm)
  if (anyNA(nm) || any(!nzchar(nm))) cleo_fail("E406", sprintf("%s (%s): %d motifs without a name", path, what, sum(is.na(nm) | !nzchar(nm))))
  fp <- cleo_pwm_fingerprint(pwm)
  cat(sprintf("INFO   %s PWMs %s: md5 %s | fingerprint %s\n", what, path, unname(tools::md5sum(path)), fp))
  if (!is.null(expected_fingerprint) && length(expected_fingerprint) == 1 && !is.na(expected_fingerprint) && expected_fingerprint != "TODO") {
    if (!identical(fp, expected_fingerprint))
      cleo_fail("E406", sprintf("%s (%s): fingerprint '%s', resources/manifest.yaml records '%s' (a different or damaged PWM file)", path, what, fp, expected_fingerprint))
  } else cat(sprintf("NOTE   %s PWMs: no fingerprint recorded in resources/manifest.yaml, not checked\n", what))
  pwm
}

# Motif -> genes (SKIN JASPARCOREPRED.R:155-158): name() upper-cased, dimers split on "::", one row per (motif, gene).
cleo_motif_genes <- function(ids, names) {
  parts <- lapply(strsplit(names, "::", fixed = TRUE), function(g) unique(toupper(trimws(g))))
  data.frame(motif = rep(ids, lengths(parts)), gene = unlist(parts), stringsAsFactors = FALSE)
}

# UNVALIDATED filters (SKIN JASPARUNVALPRED.R:75-93): species tag in `species` (skipped when the file has no tags), no
# dimers unless keep_dimers. Returns the logical keep vector.
cleo_unval_keep <- function(pwm, species, keep_dimers) {
  sp <- vapply(seq_along(pwm), function(i) { s <- TFBSTools::tags(pwm[[i]])$species
    if (is.null(s)) NA_character_ else paste(unlist(s), collapse = ";") }, character(1))
  keep <- rep(TRUE, length(pwm))
  if (length(species)) {
    if (all(is.na(sp))) cat("NOTE   no species tags in the UNVALIDATED PWM file: species filter skipped (as Skin)\n")
    else keep <- keep & vapply(strsplit(ifelse(is.na(sp), "", sp), ";"), function(s) any(s %in% species), logical(1))
  }
  if (!isTRUE(keep_dimers)) keep <- keep & !grepl("::", TFBSTools::name(pwm), fixed = TRUE)
  keep
}

# ── Motif scan (SKIN JASPARCOREPRED.R:82-107) ─────────────────────────────────────────────────────────────────────
# motifmatchr positions at p.cutoff (background = the scanned peaks, motifmatchr's default), each hit assigned to the
# first peak it overlaps; centre filter |hit centre - peak centre| <= centre_w (0 = off); best score per (motif, peak).
# Returns list(df = motif, peak (index into gr), score, dist; n_raw; n_centre; offsets of the raw hits).
cleo_scan_motifs <- function(pwm, gr, p_cutoff, centre_w, genome) {
  pos <- motifmatchr::matchMotifs(pwms = pwm, subject = gr, genome = genome, out = "positions", p.cutoff = p_cutoff)
  if (!identical(names(pos), names(pwm))) cleo_fail("E901", "motifmatchr returned the motifs in another order or with other names")
  hits <- unlist(pos, use.names = TRUE)
  hits$motif <- names(hits); names(hits) <- NULL
  ov <- GenomicRanges::findOverlaps(hits, gr, select = "first")
  hits <- hits[!is.na(ov)]; ov <- ov[!is.na(ov)]
  offset <- (BiocGenerics::start(hits) + BiocGenerics::end(hits)) / 2 - (BiocGenerics::start(gr)[ov] + BiocGenerics::end(gr)[ov]) / 2
  df <- data.frame(motif = hits$motif, peak = ov, score = hits$score, dist = abs(offset), stringsAsFactors = FALSE)
  n_raw <- nrow(df)
  if (centre_w > 0) df <- df[df$dist <= centre_w, ]
  n_centre <- nrow(df)
  # SKIN :106-107 (this order feeds the cap). dist = |hit centre - peak centre| of the kept hit: the best-scoring one,
  # the closest of them if several share the best score (adds a sort key after Skin's; scores and order are unchanged)
  df <- df[order(df$motif, df$peak, -df$score, df$dist), ]
  df <- df[!duplicated(df[, c("motif", "peak")]), c("motif", "peak", "score", "dist")]
  rownames(df) <- NULL
  list(df = df, n_raw = n_raw, n_centre = n_centre, offset = offset)
}

# ── Promiscuity cap (SKIN JASPARCOREPRED.R:109-126) with the tie handling of (prior.motifs.cap_ties) ──────────
# A motif hitting more than n_keep = ceiling(max_frac x n_peaks) peaks keeps its best-scoring peaks. cut = the score of
# its n_keep-th best peak. At p < 1e-05 short motifs give one score for many hits, so the cut usually falls inside a
# tie. Modes (default summit_then_accessibility):
#   summit_then_accessibility  exactly n_keep peaks: all peaks scoring > cut, then the tied peaks by (1) the distance of
#                 the motif hit to the peak centre (smaller first; ArchR peaks are summit +/- 250 bp, so the centre is
#                 the summit), (2) the peak's mean accessibility over all metacells of the run (higher first; `access`,
#                 one value per scanned peak), (3) random (set.seed(seed) per motif, the still-tied peaks sorted by name
#                 first, so the choice does not depend on the input order)
#   random        exactly n_keep: all peaks > cut + a random sample of the tied ones (as step 3)
#   keep_all      every peak scoring >= cut (may keep more than n_keep; deterministic, order-free)
#   legacy_order  Skin: stable sort by score, ties in the order of df (peak index = genomic order of the scan); the
#                 Skin reproduction only (a chromosome bias for single-score motifs)
# df must be in the order cleo_scan_motifs returns. Returns list(df = kept rows, table = one row per capped motif:
# n_hits, cut_score, n_tied, n_by_summit, n_by_accessibility, n_random (tied peaks whose fate each step decided / left
# to chance), n_kept).
cleo_cap_motifs <- function(df, n_peaks, max_frac, mode, peak_names, seed = 42L, access = NULL) {
  empty <- data.frame(motif = character(0), n_hits = integer(0), n_keep = integer(0), cut_score = numeric(0), n_above_cut = integer(0),
                      n_tied = integer(0), n_by_summit = integer(0), n_by_accessibility = integer(0), n_random = integer(0),
                      n_kept = integer(0), cut_in_tie = logical(0))
  if (max_frac <= 0) return(list(df = df, table = empty, n_keep = NA_integer_))
  if (!mode %in% c("summit_then_accessibility", "random", "keep_all", "legacy_order")) cleo_fail("E901", sprintf("unknown cap_ties mode %s", mode))
  if (mode == "summit_then_accessibility" && (is.null(access) || length(access) != length(peak_names) || anyNA(access)))
    cleo_fail("E901", "cap_ties summit_then_accessibility needs one accessibility value per scanned peak")
  n_keep <- as.integer(ceiling(max_frac * n_peaks))
  per <- table(df$motif)
  over <- sort(names(per)[per > n_keep], method = "radix")
  if (!length(over)) return(list(df = df, table = empty, n_keep = n_keep))
  # step: among candidates `d`, keep `need` by value v (decreasing if higher_first); returns kept rows + the still-tied
  # rows (sharing the boundary value, more than the places left) + how many places are left for them
  split_by <- function(d, v, need, higher_first) {
    o <- order(if (higher_first) -v else v); vb <- v[o][need]
    better <- if (higher_first) v > vb else v < vb
    at <- v == vb
    if (sum(better) + sum(at) == need) return(list(keep = d[better | at, ], tied = d[0, ], need = 0L))
    list(keep = d[better, ], tied = d[at, ], need = need - sum(better))
  }
  pick_random <- function(td, need) {
    td <- td[order(cleo_c_rank(peak_names[td$peak])), ]
    set.seed(seed)
    td[sort(sample.int(nrow(td), need)), ]
  }
  rows <- list(); keep_parts <- list()
  for (m in over) {
    d <- df[df$motif == m, ]
    cut <- sort(d$score, decreasing = TRUE)[n_keep]
    above <- d$score > cut; tied <- d[d$score == cut, ]
    need <- n_keep - sum(above)
    n_sum <- 0L; n_acc <- 0L; n_rnd <- 0L
    k <- if (mode == "legacy_order") {
      d[order(-d$score), ][seq_len(n_keep), ]                          # SKIN :117 (order() is stable)
    } else if (mode == "keep_all") {
      d[d$score >= cut, ]
    } else if (nrow(tied) == need) {
      d[d$score >= cut, ]
    } else if (mode == "random") {
      n_rnd <- nrow(tied)
      rbind(d[above, ], pick_random(tied, need))
    } else {
      s1 <- split_by(tied, tied$dist, need, FALSE)
      n_sum <- nrow(tied) - nrow(s1$tied)
      kept <- s1$keep
      if (s1$need > 0) {
        s2 <- split_by(s1$tied, access[s1$tied$peak], s1$need, TRUE)
        n_acc <- nrow(s1$tied) - nrow(s2$tied); kept <- rbind(kept, s2$keep)
        if (s2$need > 0) { n_rnd <- nrow(s2$tied); kept <- rbind(kept, pick_random(s2$tied, s2$need)) }
      }
      rbind(d[above, ], kept)
    }
    keep_parts[[m]] <- k
    rows[[m]] <- data.frame(motif = m, n_hits = nrow(d), n_keep = n_keep, cut_score = cut, n_above_cut = sum(above), n_tied = nrow(tied),
                            n_by_summit = n_sum, n_by_accessibility = n_acc, n_random = n_rnd, n_kept = nrow(k),
                            cut_in_tie = nrow(tied) > need, stringsAsFactors = FALSE)
  }
  out <- rbind(df[!df$motif %in% over, ], do.call(rbind, keep_parts))
  rownames(out) <- NULL
  list(df = out, table = do.call(rbind, rows), n_keep = n_keep)
}

# Mean peak accessibility for the summit_then_accessibility tie-break: mean over ALL metacells of
# all samples of log1p(CP10k), CP10k from the metacell's raw ATAC counts over ALL its peaks (depth-normalised, so a
# deeply sequenced sample or metacell does not dominate; the same transform as the metacell objects' X, but computed
# here from the checked counts layer so it holds for every entry point). From the run's own data only.
# paths: metacell .h5mu files (one per sample); peaks: names to return. Needs read_h5mu.R (module 03, rhdf5).
cleo_mean_accessibility <- function(paths, peaks) {
  tot <- numeric(length(peaks)); n_mc <- 0L
  for (f in paths) {
    x <- cleo_read_h5mu_counts(f, "atac")
    i <- match(peaks, x$features)
    if (anyNA(i)) cleo_fail("E404", sprintf("%d scanned peaks are not in %s (e.g. %s)", sum(is.na(i)), f, peaks[is.na(i)][1]))
    cs <- Matrix::colSums(x$counts); cs[cs == 0] <- 1
    y <- x$counts[i, , drop = FALSE] %*% Matrix::Diagonal(x = 1e4 / cs)
    y@x <- log1p(y@x)
    tot <- tot + Matrix::rowSums(y); n_mc <- n_mc + ncol(y)
  }
  list(mean = tot / n_mc, n_metacells = n_mc)
}

# Motif hits -> TF-peak edges (SKIN JASPARCOREPRED.R:151-178): a gene hits a peak if ANY of its motifs does.
# Returns data.frame(tf, peak, method, motif_ids (";"-joined, C-locale order), best_score); genes in drop_genes removed
# (UNVALIDATED: genes with a CORE motif, JASPARUNVALPRED.R:178-185).
cleo_motif_edges <- function(df, pwm_ids, pwm_names, peak_names, method, drop_genes = character(0)) {
  m2g <- cleo_motif_genes(pwm_ids, pwm_names)
  m2g <- m2g[!m2g$gene %in% drop_genes, ]
  e <- data.table::as.data.table(merge(df, m2g, by = "motif"))
  if (!nrow(e)) return(data.frame(tf = character(0), peak = character(0), method = character(0), motif_ids = character(0),
                                  best_score = numeric(0), stringsAsFactors = FALSE))
  e[, peak_name := peak_names[peak]]
  out <- e[, .(motif_ids = paste(sort(unique(motif), method = "radix"), collapse = ";"), best_score = max(score)), by = .(gene, peak_name)]
  out <- data.frame(tf = out$gene, peak = out$peak_name, method = method, motif_ids = out$motif_ids, best_score = out$best_score,
                    stringsAsFactors = FALSE)
  out[order(cleo_c_rank(out$tf), cleo_c_rank(out$peak)), ]
}

# ── General prior (prebuilt per-tissue file; builder in builders/) ────────────────────────────────────────
# Columns node_1, node_2, method; EVERY row has exactly one region node "chr-start-end" (SKIN cleanvalr.R:39-47 checked
# the first row of each method only; builder :108-112 every row). E407.
cleo_check_general_prior <- function(pn, path) {
  need <- c("node_1", "node_2", "method")
  if (!all(need %in% names(pn))) cleo_fail("E407", sprintf("%s: columns %s needed, found %s", path, paste(need, collapse = ", "), paste(names(pn), collapse = ", ")))
  pn <- data.table::as.data.table(pn)[, ..need]
  for (k in need) pn[[k]] <- as.character(pn[[k]])
  bad <- is.na(pn$node_1) | is.na(pn$node_2) | is.na(pn$method) | !nzchar(pn$node_1) | !nzchar(pn$node_2) | !nzchar(pn$method)
  if (any(bad)) cleo_fail("E407", sprintf("%s: %d rows with an empty node or method", path, sum(bad)))
  r1 <- grepl(REGION_RE, pn$node_1); r2 <- grepl(REGION_RE, pn$node_2)
  if (any(!xor(r1, r2))) {
    i <- which(!xor(r1, r2))[1]
    ex <- if (cleo_is_genehancer(pn$method[i])) "<GeneHancer row not shown (licence)>" else paste(pn$node_1[i], pn$node_2[i], sep = " | ")
    cleo_fail("E407", sprintf("%s: %d rows do not link exactly one region (chr-start-end, plain integers) to one gene/TF, e.g. row %d (%s): %s",
                              path, sum(!xor(r1, r2)), i, pn$method[i], ex))
  }
  reg <- ifelse(r1, pn$node_1, pn$node_2)
  p <- data.table::tstrsplit(reg, "-", fixed = TRUE)
  bad <- which(as.numeric(p[[3]]) < as.numeric(p[[2]]))
  if (length(bad)) cleo_fail("E407", sprintf("%s: %d regions with end < start, e.g. %s", path, length(bad),
                                             if (cleo_is_genehancer(pn$method[bad[1]])) "<a GeneHancer row, not shown (licence)>" else reg[bad[1]]))
  n0 <- sum(as.numeric(p[[3]]) == as.numeric(p[[2]]))
  if (n0) cat(sprintf("NOTE   %s: %d rows with a zero-length region (start = end, e.g. a 1-bp GFF element read as BED): they share no base with any peak and are not mapped\n", path, n0))
  pn
}

cleo_read_general_prior <- function(path) {
  if (!file.exists(path) || file.info(path)$size == 0)
    cleo_fail("E407", sprintf("%s is missing or empty (prior.source / prior.tissue_preset; resources_download fetches a downloadable preset into resources.cache_dir: rerun, or copy the file there)", path))
  pn <- tryCatch(as.data.frame(arrow::read_parquet(path)), error = function(e) cleo_fail("E407", sprintf("%s cannot be read as parquet: %s", path, conditionMessage(e))))
  cleo_check_general_prior(pn, path)
}

# Region -> peak (SKIN prepValr.R + valr_pn.R:41 + cleanvalr.R:26-63): regions read as BED (0-based start, as valr; this
# also holds for layers whose source is 1-based, e.g. GeneHancer GFF coordinates: Skin's convention, kept),
# >= 1 shared base with a peak (half-open: [start0, end) -> [start0 + 1, end]); the region is replaced by the NAME of
# every peak it overlaps, in the column that held it. Peaks = ALL peaks of the peak set. Exact duplicates are
# removed within each method (CreatePriorNet.R:101-114).
cleo_map_regions <- function(pn, peaks) {
  pn <- data.table::as.data.table(pn)
  r1 <- grepl(REGION_RE, pn$node_1)
  pn[, `:=`(region = ifelse(r1, node_1, node_2), other = ifelse(r1, node_2, node_1), region_first = r1)]
  u <- unique(pn$region)
  p <- data.table::tstrsplit(u, "-", fixed = TRUE)
  st <- as.numeric(p[[2]]); en <- as.numeric(p[[3]])
  # Strict BED semantics: >= 1 shared base. A zero-length region (start = end) shares no base with anything, so it maps
  # to no peak (IRanges would otherwise count an empty range as overlapping a range that contains it).
  # NOTE: valr::bed_intersect, which Skin used, ALSO reports book-ended (touching) intervals and zero-length
  # regions inside or at the edge of a peak (".overlap 0"); Cleo does not. On the Skin data this changes no row among the
  # 1,701 genes x 4,899 ELS peaks nor among the 245 features (tests/reproduction/module04; counts in the port report).
  u <- u[en > st]
  if (!length(u)) return(data.table::data.table(node_1 = character(0), node_2 = character(0), method = character(0)))
  p <- data.table::tstrsplit(u, "-", fixed = TRUE)
  rg <- GenomicRanges::GRanges(p[[1]], IRanges::IRanges(as.numeric(p[[2]]) + 1, as.numeric(p[[3]])))
  pg <- GenomicRanges::GRanges(peaks$chr, IRanges::IRanges(peaks$start0 + 1, peaks$end))
  suppressWarnings(h <- GenomicRanges::findOverlaps(rg, pg))           # warnings = chromosomes in only one set
  map <- data.table::data.table(region = u[S4Vectors::queryHits(h)], peak = peaks$name[S4Vectors::subjectHits(h)])
  m <- merge(pn, map, by = "region", allow.cartesian = TRUE)
  out <- m[, .(node_1 = ifelse(region_first, peak, other), node_2 = ifelse(region_first, other, peak), method)]
  unique(out)
}

# Read a prior edge table (node_1, node_2, method; .tsv or .tsv.gz) as text, UTF-8 (the "±" of TSS±25kb in any locale).
# A table written EMPTY by cleo_write_table (common/cleo_tables.R, sourced by the calling script) starts with a
# "# CLEO: this step ran; 0 rows passed (...)" line: skipped (only that line), 0 rows with the columns.
cleo_read_prior_tsv <- function(path) {
  if (!exists("cleo_table_skip", mode = "function"))
    cleo_fail("E901", "cleo_read_prior_tsv: source workflow/scripts/common/cleo_tables.R first (empty-table reader)")
  d <- utils::read.delim(path, colClasses = "character", na.strings = character(0), check.names = FALSE, quote = "",
                         comment.char = "", encoding = "UTF-8", skip = cleo_table_skip(path))
  if (!all(c("node_1", "node_2", "method") %in% names(d))) cleo_fail("E901", sprintf("%s: columns node_1, node_2, method expected", path))
  data.table::as.data.table(d)[, .(node_1, node_2, method)]
}

# ── Restriction to the data (= CreatePriorNet.R:46, 84-114 only) ───────────────────────────────────────────
# Keep a row if BOTH nodes are variable genes or variable peaks; exact duplicates removed within each method;
# cross-method duplicates kept (module 05 collapses to unique pairs, prepare_real_prior.R:16-17).
cleo_restrict_prior <- function(pn, nodes) {
  pn <- data.table::as.data.table(pn)
  unique(pn[node_1 %in% nodes & node_2 %in% nodes, .(node_1, node_2, method)])
}

# ── TF list (= SKIN identifyTFs.R:31-68) ────────────────────────────────────────────────────────────────────
# Lambert 2018 table: present, the recorded md5 (resources/manifest.yaml), read as text (E406). Shared by
# prior_identify_tfs (module 04) and feat_tf_candidates (module 03 identity TFs) so both read the same file.
cleo_read_lambert <- function(path, md5_expected) {
  if (!file.exists(path) || file.info(path)$size == 0)
    cleo_fail("E406", sprintf("%s is missing or empty. resources_download fetches it into resources.cache_dir (rerun), or copy the Lambert 2018 table (DatabaseExtract_v_1.01.csv, md5 in resources/manifest.yaml) into resources.cache_dir", path))
  md5 <- unname(tools::md5sum(path))
  cat(sprintf("INFO   Lambert table %s: md5 %s (expected %s)\n", path, md5, md5_expected))
  if (!identical(md5, as.character(md5_expected)))
    cleo_fail("E406", sprintf("%s: md5 %s, resources/manifest.yaml records %s (not Lambert v_1.01, or damaged)", path, md5, md5_expected))
  utils::read.csv(path, check.names = FALSE, colClasses = "character", na.strings = character(0))
}

# The Lambert human TFs: "Is TF?" == "Yes" with a symbol, one row per upper-case symbol (first wins); column up =
# toupper(symbol), the matching key (as Skin). ONE definition for module 04's TF rule and module 03's identity TFs.
cleo_lambert_tfs <- function(lambert) {
  need <- c("HGNC symbol", "Is TF?", "DBD", "TF assessment")
  if (!all(need %in% names(lambert))) cleo_fail("E406", sprintf("Lambert table: columns %s needed", paste(need, collapse = ", ")))
  lam <- lambert[lambert[["Is TF?"]] == "Yes" & !is.na(lambert[["HGNC symbol"]]) & lambert[["HGNC symbol"]] != "", ]
  lam$up <- toupper(lam[["HGNC symbol"]])
  lam[!duplicated(lam$up), ]
}

# TF candidates (identity TFs, rule feat_tf_candidates): every Lambert TF with has_core_motif = >= 1 motif
# in the JASPAR CORE PWM file (motif_genes = cleo_motif_genes(...)$gene, as in prior_identify_tfs). Columns: gene (the
# Lambert spelling), up, dbd, tf_assessment, has_core_motif; C-locale order of up.
cleo_tf_candidates <- function(lambert, motif_genes) {
  lam <- cleo_lambert_tfs(lambert)
  out <- data.frame(gene = lam[["HGNC symbol"]], up = lam$up, dbd = lam$DBD, tf_assessment = lam[["TF assessment"]],
                    has_core_motif = lam$up %in% toupper(motif_genes), stringsAsFactors = FALSE)
  out <- out[order(cleo_c_rank(out$up)), ]
  rownames(out) <- NULL
  out
}

# TF = variable gene AND Lambert 2018 "Is TF?" == "Yes" AND >= 1 motif in the JASPAR CORE PWM file (motif availability,
# not hits: independent of the prior), + extra_tfs that are Lambert TFs AND variable genes (others ignored -> W402).
# identity_tfs: the genes module 03 added by the identity-TF rule (variable_genes.tsv identity_tf TRUE).
# They are TFs by the same criteria (module 03 used cleo_tf_candidates on the same two files); they are only labelled
# (column identity_tf, reason "identity_tf: ..."). One without a CORE motif here = the two modules read different
# resource files -> E414.
# Gene spelling is kept from the variable-gene table; matching is upper-case (as Skin).
cleo_identify_tfs <- function(lambert, genes, motif_genes, extra_tfs, identity_tfs = character(0)) {
  lam <- cleo_lambert_tfs(lambert)
  extra <- unique(toupper(as.character(extra_tfs)))
  cand <- data.frame(feature = genes[toupper(genes) %in% lam$up], stringsAsFactors = FALSE)
  cand$up <- toupper(cand$feature)
  i <- match(cand$up, lam$up)
  cand$dbd <- lam$DBD[i]; cand$tf_assessment <- lam[["TF assessment"]][i]
  cand$has_core_motif <- cand$up %in% toupper(motif_genes)
  cand$extra <- cand$up %in% extra
  cand$identity_tf <- cand$feature %in% as.character(identity_tfs)
  bad <- setdiff(as.character(identity_tfs), cand$feature[cand$has_core_motif])
  if (length(bad))
    cleo_fail("E414", sprintf("module 03 added %s as identity TF(s), but here %s not a Lambert TF with a JASPAR CORE motif: modules 03 and 04 read different Lambert / PWM files",
                              paste(bad, collapse = ", "), if (length(bad) == 1) "it is" else "they are"))
  cand$selected <- cand$has_core_motif | cand$extra
  cand$reason <- ifelse(cand$identity_tf, "identity_tf: Lambert TF + JASPAR CORE motif + top mean expression in every sample (features.identity_tfs; added by module 03)",
                 ifelse(cand$has_core_motif, "Lambert TF + variable gene + JASPAR CORE motif",
                 ifelse(cand$extra, "Lambert TF + variable gene + listed exception (prior.extra_tfs)",
                        "excluded: Lambert TF + variable gene but no motif in the JASPAR CORE PWM file")))
  cand <- cand[order(!cand$selected, cleo_c_rank(cand$feature)), c("feature", "dbd", "tf_assessment", "has_core_motif", "extra", "identity_tf", "selected", "reason")]
  rownames(cand) <- NULL
  list(selection = cand, tfs = cand[cand$selected, c("feature", "dbd", "tf_assessment", "has_core_motif", "extra", "identity_tf")],
       ignored_extra = setdiff(extra, toupper(cand$feature)), n_lambert = nrow(lam))
}

# ── TSS ±25 kb layer (an in-pipeline module 04 step, rule prior_tss_links) ─────────────────
# Port of the fixed Skin prior builder (build_skin_prior_Sept2026.R:59-81; NOT the V1/V2 gene-body
# overlap, V1MISC/2_TSS.R:25-35): every RefSeq transcript (type "transcript", standard chromosomes chr1-22, X, Y; no
# chrM) gives its strand-aware TSS (+ strand: start; - strand: end) and a window [TSS - flank, TSS + flank] (1-based,
# both ends included; 50,001 bp for flank 25 kb; clipped at 1). A peak is linked to the transcript's gene when it shares
# >= 1 base with the window (peak BED [start0, end) = [start0 + 1, end]). One row per (peak, gene).
# Skin wrote the window as a "chr-start-end" ID that the general-prior mapping then read as BED (0-based start), so its
# effective window began one base later: [TSS - flank + 1, TSS + flank]. Checked on the Skin data: both readings
# give the same 542 rows among the 1,701 genes x 4,899 ELS peaks and the same 30 rows of the 245 set (over all 65,536
# GRETA peaks: 119,747 vs 119,745 links); so Cleo uses the exact window, no legacy switch.
cleo_read_refseq_transcripts <- function(path) {
  gtf <- rtracklayer::import(path)
  tx <- gtf[gtf$type == "transcript"]; rm(gtf)
  data.frame(chr = as.character(GenomicRanges::seqnames(tx)), start = BiocGenerics::start(tx), end = BiocGenerics::end(tx),
             strand = as.character(BiocGenerics::strand(tx)), gene = as.character(tx$gene_name), stringsAsFactors = FALSE)
}

cleo_tss_windows <- function(tx, flank = 25000) {
  tx <- tx[tx$chr %in% STD_CHROMS & !is.na(tx$gene) & nzchar(tx$gene) & tx$strand %in% c("+", "-"), ]
  tss <- ifelse(tx$strand == "+", tx$start, tx$end)
  w <- unique(data.frame(chr = tx$chr, start = pmax(1, tss - flank), end = tss + flank,
                         gene = tx$gene, stringsAsFactors = FALSE))
  w
}

cleo_tss_links <- function(windows, peaks) {
  wg <- GenomicRanges::GRanges(windows$chr, IRanges::IRanges(windows$start, windows$end))
  pg <- GenomicRanges::GRanges(peaks$chr, IRanges::IRanges(peaks$start0 + 1, peaks$end))
  suppressWarnings(h <- GenomicRanges::findOverlaps(pg, wg))
  out <- unique(data.table::data.table(node_1 = peaks$name[S4Vectors::queryHits(h)], node_2 = windows$gene[S4Vectors::subjectHits(h)],
                                       method = TSS_LABEL))
  out[order(cleo_c_rank(node_1), cleo_c_rank(node_2))]
}

# ── General-prior builder only (builders/build_general_prior.R): GeneHancer, ALL connected genes per element ─────────────────────────────────────────────────────────────────
# GFF attribute column: "genehancer_id=GH..;connected_gene=A;score=1.2;connected_gene=B;score=0.4;..." (score after
# its gene). One row per (element, connected gene) (genehancer_skin_prior_Sept2026.R:29-53). rtracklayer::import() keeps
# only ONE value of a repeated attribute (the last connected gene), so the GFF is parsed by hand.
cleo_genehancer_links_from_gff <- function(gff_path) {
  x <- readLines(gff_path)
  x <- x[grepl("^chr[0-9XYM]+\t", x)]
  gff <- data.table::fread(text = x, sep = "\t", header = FALSE, quote = "",
                           col.names = c("chr", "source", "type", "start", "end", "score", "strand", "phase", "attr"))
  kv <- strsplit(gff$attr, ";", fixed = TRUE)
  flat <- trimws(unlist(kv)); row <- rep(seq_len(nrow(gff)), lengths(kv))
  is_id <- startsWith(flat, "genehancer_id="); is_g <- startsWith(flat, "connected_gene="); is_s <- startsWith(flat, "score=")
  if (sum(is_id) != nrow(gff)) stop("GeneHancer GFF: not exactly one genehancer_id per element")
  if (sum(is_g) != sum(is_s) || !all(which(is_s) == which(is_g) + 1)) stop("GeneHancer GFF: every connected_gene must be followed by its score")
  id <- character(nrow(gff)); id[row[is_id]] <- sub("^genehancer_id=", "", flat[is_id])
  long <- data.table(i = row[is_g], gene = sub("^connected_gene=", "", flat[is_g]), assoc_score = as.numeric(sub("^score=", "", flat[is_s])))
  if (anyNA(long$assoc_score)) stop("GeneHancer GFF: non-numeric scores")
  long[, `:=`(GHid = id[i], chr = gff$chr[i], start = gff$start[i], end = gff$end[i], type = gff$type[i])]
  per <- long[, .N, by = i]$N
  cat(sprintf("GeneHancer GFF: %d elements | %d element-gene links | genes per element median %g, max %d\n", nrow(gff), nrow(long), median(per), max(per)))
  long[, -"i"]
}
