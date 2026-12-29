# Network CALLING helpers: which pairs of a saved all-pairs edge table are "in" a network.
# Sourced by call_network.R (module 05) after cleo_common.R (every function takes plain vectors / tables):
#   source(file.path(snakemake@scriptdir, "..", "05_cleo", "cleo_common.R"))
#   source(file.path(snakemake@scriptdir, "..", "05_cleo", "call_lib.R"))
# NOTHING IS REFITTED: the networks' partial correlations are read from the saved edges.tsv.gz; only the empirical null
# of each network (fdrtool, the same call as p_nonnull() in cleo_common.R) is fitted again on ALL its pairs, to get the
# local FDR (lfdr; the table holds P(non-null) = 1 - lfdr) and, for reference only, fdrtool's tail-area q-value.
# Two calling modes (config cleo.calling.mode):
#   global_fdr (default): the network is called at an ESTIMATED NETWORK FDR <= cleo.calling.network_fdr (0.15), the
#                         estimated FDR of a called set being the MEAN local FDR of its edges (Efron 2007; the adaptive
#                         procedure of Sun & Cai 2007): among the pairs with P(non-null) > lfdr_cut, sorted by lfdr, the
#                         LARGEST prefix whose mean lfdr <= network_fdr (call_mean_lfdr). Each network has its own fit.
#                         (Earlier rule: q-value <= network_fdr. That rule broke on networks where fdrtool's
#                         censoring cutoff is pinned at the 99th percentile of |pcor| -- see call_mean_lfdr.)
#   local_p            : the old rule, P(non-null) > a cut of cleo.network.p_cuts, read from the SAVED P columns
#                         (byte-identical called sets to cleo_build_network; the Skin reproduction).
# Strict eGRN: an edge with an Enhancer on one side and a TF or gene (HVG) on the other (never enhancer-enhancer, never
# TF/gene-TF/gene). Node types come from the module 05 selected features table (type TF | HVG | Enhancer, E512).
# global_fdr: the strict network has its OWN call inside the full called set (call_strict); local_p: the
# strict network is the strict filter of the P-cut network (unchanged).

CALL_TYPES <- c("TF", "HVG", "Enhancer")

# ---- node and edge types -----------------------------------------------------------------------------------------
# feature -> type from selected_features.tsv (columns feature, type). A missing, empty or unknown type, or a feature
# listed twice, stops the run (E512): the strict filter must never guess a type.
call_node_types <- function(path) {
  ft <- fread(path, sep = "\t", na.strings = c("", "NA"))
  if (!all(c("feature", "type") %in% names(ft))) cleo_fail("E512", sprintf("%s: needs columns feature, type", path))
  dup <- ft$feature[duplicated(ft$feature)]
  if (length(dup)) cleo_fail("E512", sprintf("%s: features listed twice: %s", path, paste(head(dup), collapse = ", ")))
  bad <- ft[is.na(type) | !type %in% CALL_TYPES]
  if (nrow(bad)) cleo_fail("E512", sprintf("%s: %d feature(s) without a type TF / HVG / Enhancer: %s", path, nrow(bad),
                                           paste(head(sprintf("%s (%s)", bad$feature, bad$type)), collapse = ", ")))
  setNames(ft$type, ft$feature)
}

# Undirected edge type of each pair: "TF-enhancer", "enhancer-gene" (the two STRICT types) or "other".
# A node absent from the features table stops the run (E512); so does a type_1 / type_2 column (written by the network
# rules) that disagrees with the features table (the table and the network would describe different runs).
call_edge_types <- function(n1, n2, ftype, saved_t1 = NULL, saved_t2 = NULL, label = "") {
  miss <- setdiff(unique(c(n1, n2)), names(ftype))
  if (length(miss)) cleo_fail("E512", sprintf("%s: %d node(s) of the edge table have no type in the features table: %s",
                                              label, length(miss), paste(head(miss), collapse = ", ")))
  t1 <- unname(ftype[n1]); t2 <- unname(ftype[n2])
  if (!is.null(saved_t1) && (any(saved_t1 != t1) || any(saved_t2 != t2)))
    cleo_fail("E512", sprintf("%s: type_1 / type_2 of the edge table differ from the features table (%d pairs)", label,
                              sum(saved_t1 != t1 | saved_t2 != t2)))
  enh1 <- t1 == "Enhancer"; enh2 <- t2 == "Enhancer"
  other <- ifelse(enh1, t2, t1)                       # the non-enhancer side of a pair with exactly one enhancer
  one_enh <- xor(enh1, enh2)
  et <- ifelse(one_enh & other == "TF", "TF-enhancer", ifelse(one_enh & other == "HVG", "enhancer-gene", "other"))
  list(type_1 = t1, type_2 = t2, edge_type = et, strict = et != "other")
}

# ---- empirical null of ONE network on ALL its pairs --------------------------------------------------------------
# Same fdrtool call as p_nonnull() (cleo_common.R), keeping the tail-area q-value as well (reported, not used to call).
call_fdr_fit <- function(w) {
  if (anyNA(w)) cleo_fail("E513", sprintf("%d NA partial correlations", sum(is.na(w))))
  fd <- fdrtool(w, statistic = "correlation", plot = FALSE, verbose = FALSE)
  list(lfdr = fd$lfdr, qval = fd$qval, p = 1 - fd$lfdr, eta0 = unname(fd$param[1, "eta0"]))
}

# The refitted null must reproduce the P(non-null) the network rule saved (same pcors, same call). The saved pcors are
# text (15 significant digits), so the refit differs by rounding only: measured on 116 real tables (T2D +
# monocyte fused + single-sample networks, keratinocytes) <= 8.2e-5 (fdrtool reacts to 1e-15 input changes by
# up to ~1e-6..1e-4). Tolerance 1e-3 = 10x that; a table made from other pcors / another null differs by 0.1-1: E514.
CALL_REFIT_TOL <- 1e-3
call_check_refit <- function(p_fresh, p_saved, label) {
  d <- max(abs(p_fresh - p_saved))
  cat(sprintf("REFIT  [%s]: max |P(non-null) refit - saved| = %.3g (tolerance %g)\n", label, d, CALL_REFIT_TOL))
  if (!is.finite(d) || d > CALL_REFIT_TOL)
    cleo_fail("E514", sprintf("%s: the refitted local FDR differs from the saved P(non-null) by %.3g (> %g)", label, d, CALL_REFIT_TOL))
  invisible(d)
}

# ---- the global_fdr call rule: estimated network FDR = mean local FDR ---------------
# Among the pairs with P(non-null) = 1 - lfdr > lfdr_cut (the calibration's cut, 0.5: the called network is always a
# subset of the network the prior strength was calibrated and checked on), sorted by lfdr ascending (ties: |pcor|
# descending, then node_1, node_2 by name: deterministic, locale-independent), take the LARGEST prefix whose mean lfdr
# <= fdr. lfdr is sorted ascending, so the running mean never decreases and the prefix is unique. The mean lfdr of a
# called set estimates its false discovery rate (Efron B 2007 Ann Stat 35:1351-1377); calling the largest set with
# mean lfdr <= fdr is the adaptive procedure of Sun W & Cai TT 2007 JASA 102:901-912; lfdr from fdrtool (Strimmer K
# 2008 BMC Bioinformatics 9:303).
# WHY NOT fdrtool's q-value (the rule before): fdrtool fits its null below a censoring cutoff x0 found by fndr.cutoff(),
# which is capped at the 99th percentile of |pcor| (MAXPCT0 = 0.99). When the cap binds ("pinned";
# two monocyte batch-2 donors), lfdr is >= 0.5 (often exactly 1) for the pairs below x0 while the tail-area
# q-value, computed from the fitted model's F, keeps growing smoothly past x0; q <= 0.15 then called pairs with
# P(non-null) <= 0.5 (142 of 453 in one of them). That is a fit artefact, not bad data. The mean-lfdr rule only takes
# pairs with P(non-null) > lfdr_cut, so it cannot call them.
# candidates (optional logical, pairs): only these pairs may be called (the STRICT call below); NULL = every pair.
# Returns: keep (logical, pairs), n_eligible, realised (= mean lfdr of the called set, NA if empty).
call_mean_lfdr <- function(lfdr, w, n1, n2, fdr, lfdr_cut, candidates = NULL) {
  if (anyNA(lfdr) || anyNA(w)) cleo_fail("E513", "NA local FDR or partial correlation")
  elig <- which(1 - lfdr > lfdr_cut & (if (is.null(candidates)) TRUE else candidates))
  o <- elig[order(lfdr[elig], -abs(w[elig]), n1[elig], n2[elig], method = "radix")]
  cm <- cumsum(lfdr[o]) / seq_along(o)
  k <- max(c(0L, which(cm <= fdr)))                         # the LARGEST prefix with mean lfdr <= fdr (literally)
  keep <- rep(FALSE, length(lfdr)); keep[o[seq_len(k)]] <- TRUE
  list(keep = keep, n_eligible = length(elig), realised = if (k > 0) cm[k] else NA_real_)
}

# ---- the STRICT call ------------------------------------------------------------------
# The strict eGRN (enhancer <-> TF / gene) gets its OWN mean-lfdr call, so its estimated FDR is also <= network_fdr
# (before, the strict network was only a filter of the called network: its mean lfdr was 0.08-0.36 on
# real data). Candidates = the strict edges INSIDE the network's full called set (so strict call <= full call); the same
# rule as call_mean_lfdr (sort by lfdr, ties |pcor| then names; the largest prefix with mean lfdr <= fdr).
# realised_fdr_strict = the mean lfdr of the strict called set (<= fdr, checked by call_check_realised, E511).
call_strict <- function(lfdr, w, n1, n2, keep, strict, fdr, lfdr_cut) {
  sel <- call_mean_lfdr(lfdr, w, n1, n2, fdr, lfdr_cut, candidates = keep & strict)
  if (any(sel$keep & !(keep & strict))) cleo_fail("E511", "strict call: an edge outside the full called set's strict edges was called")
  sel$n_candidates <- sum(keep & strict)
  sel
}

# ---- consensus ---------------------------------------------------------------------------------------------------
# called: pairs x samples logical (each sample called in ITS OWN network); W: pcors (same shape); lfdr, qval: same shape.
# An edge is in the consensus if it is called WITH THE SAME SIGN in >= k samples. The consensus sign = the sign with more
# called samples (only possible to tie when 2k <= G, i.e. an explicit small k; then the smaller k-th lfdr wins, as the
# old rule's "better sign wins", then +). lfdr / qval of a consensus edge = the k-th smallest lfdr / q-value among the
# called samples of its sign: a per-edge SUMMARY of the members' own fits (summary lfdr_basis "consensus_kth_member").
# There is no fitted consensus null, so their mean is NOT an estimated FDR of the consensus network (it can exceed
# network_fdr; each MEMBER's called set is the one held to network_fdr).
call_consensus <- function(called, W, lfdr, qval, k) {
  stopifnot(identical(dim(called), dim(W)), identical(dim(called), dim(lfdr)), identical(dim(called), dim(qval)))
  kth <- function(m, msk) apply(ifelse(msk, m, Inf), 1, function(v) { v <- sort(v); if (length(v) >= k) v[k] else Inf })
  pos <- called & W > 0; neg <- called & W < 0
  npos <- rowSums(pos); nneg <- rowSums(neg)
  lp <- kth(lfdr, pos); ln <- kth(lfdr, neg)
  okp <- npos >= k; okn <- nneg >= k
  take_pos <- okp & (!okn | npos > nneg | (npos == nneg & lp <= ln))
  take_neg <- okn & !take_pos
  sg <- ifelse(take_pos, 1L, ifelse(take_neg, -1L, 0L))
  data.table(in_consensus = take_pos | take_neg, consensus_sign = sg,
             n_samples_called = ifelse(take_neg, nneg, npos), n_samples_called_opposite = ifelse(take_neg, npos, nneg),
             sign_conflict = okp & okn,
             lfdr = ifelse(take_pos, lp, ifelse(take_neg, ln, NA_real_)),
             qval = ifelse(take_pos, kth(qval, pos), ifelse(take_neg, kth(qval, neg), NA_real_)))
}

# ---- safety of a called network ----------------------------------------------------------------------------------
# Invariants of a called network, CHECKED, never assumed (E511 stops the run):
#   * global_fdr (check_p): no called edge with P(non-null) <= lfdr_cut. The prior strength is calibrated, and checked
#     by the network rules (E510), at P(non-null) > lfdr_cut; call_mean_lfdr only takes such pairs, so this can only
#     fire on an internal error.
#   * both modes: no called edge with |pcor| <= the built-in prior pcor (the prior alone could have made it: E510's rule).
# The second global_fdr invariant (realised mean lfdr of the rule's selection <= network_fdr) is call_check_realised.
# n_below_margin: called edges with |pcor| <= built-in / safety_margin (the calibration's own margin) are COUNTED only.
call_safety <- function(w, p, keep, bi, lfdr_cut, margin, label, check_p = TRUE) {
  low_p <- if (check_p) sum(keep & p <= lfdr_cut) else 0L
  low_w <- sum(keep & abs(w) <= bi)
  mk <- if (any(keep)) min(abs(w[keep])) else NA_real_
  cat(sprintf("SAFETY [%s]: %d called | weakest |pcor| %s vs built-in prior pcor %.4f | P(non-null) <= %s: %s | |pcor| <= built-in: %d -> %s\n",
              label, sum(keep), if (is.na(mk)) "NA (no edges)" else sprintf("%.4f", mk), bi, lfdr_cut,
              if (check_p) low_p else "not checked (local_p)", low_w, if (low_p + low_w == 0) "OK" else "UNSAFE"))
  if (low_p > 0) cleo_fail("E511", sprintf("%s: %d called edge(s) have P(non-null) <= %s (calibration's lfdr_cut)", label, low_p, lfdr_cut))
  if (low_w > 0) cleo_fail("E511", sprintf("%s: %d called edge(s) have |pcor| <= the built-in prior pcor %.4f", label, low_w, bi))
  list(min_abs_pcor = mk, n_below_margin = sum(keep & abs(w) <= bi / margin))
}

# global_fdr: the set call_mean_lfdr selected must have mean lfdr <= network_fdr (recomputed here from the lfdr vector,
# independently of the rule's running mean); else E511. Logged with the size of the set.
# Tolerance: mean() and the rule's cumsum() / k add the same numbers in a different way, so on
# decimal values they can differ in the last bit (lfdr .01 .01 .43: cumsum / 3 = 0.15 exactly, mean() = 0.15 + 2.8e-17).
# The check fails only above network_fdr + CALL_REALISED_TOL; a real violation is far larger.
CALL_REALISED_TOL <- 1e-12
call_check_realised <- function(lfdr, keep, fdr, label) {
  r <- if (any(keep)) mean(lfdr[keep]) else NA_real_
  ok <- is.na(r) || r <= fdr + CALL_REALISED_TOL
  cat(sprintf("FDR    [%s]: %d called | estimated network FDR (mean lfdr) %s <= %s -> %s\n", label, sum(keep),
              if (is.na(r)) "NA (no edges)" else sprintf("%.4f", r), fdr, if (ok) "OK" else "VIOLATED"))
  if (!ok) cleo_fail("E511", sprintf("%s: the called set's mean local FDR %.4f exceeds network_fdr %s", label, r, fdr))
  invisible(r)
}

# ---- PageRank on the STRICT network ------------------------------------------------------------------------------
# Undirected, weights |pcor|, igraph PRPACK (as module 11's na_pagerank centrality). Vertices = ALL nodes given (every
# feature, all types kept and reported), so every network of a run ranks the same node set; a node without strict
# edges has degree 0 and the teleport-only score.
call_pagerank <- function(n1, n2, w, nodes, types, damping) {
  if (anyDuplicated(nodes)) cleo_fail("E901", "PageRank: duplicated node names")
  g <- igraph::graph_from_data_frame(data.frame(from = n1, to = n2, weight = abs(w)), directed = FALSE,
                                     vertices = data.frame(name = nodes, type = types))
  pr <- igraph::page_rank(g, algo = "prpack", directed = FALSE, damping = damping, weights = igraph::E(g)$weight)$vector
  data.table(node = nodes, node_type = types, pagerank = unname(pr[nodes]),
             degree = unname(igraph::degree(g)[nodes]), strength = unname(igraph::strength(g, weights = igraph::E(g)$weight)[nodes]))
}

# ---- one network's summary row -----------------------------------------------------------------------------------
# lfdr_basis says what the lfdr column of called_edges.tsv.gz is:
#   network_fit          : this network's own fdrtool fit (per-sample, single, average): realised_fdr = mean lfdr of the
#                          called edges = the ESTIMATED FDR of the called network (global_fdr: <= network_fdr, E511).
#   consensus_kth_member : consensus: per edge, the k-th smallest lfdr of its called members (call_consensus); its mean
#                          is a summary of the members' evidence, NOT an FDR estimate (no fitted consensus null), so it is
#                          reported ONLY as consensus_kth_member_lfdr_mean(_strict), never in an *fdr* column.
# CONSENSUS FDR: realised_fdr of a consensus = the HIGHEST realised FDR of its member
# networks (each member's realised FDR = the mean lfdr of ITS called edges, from its own fit; <= network_fdr in
# global_fdr): "every member network was called at an estimated FDR <= this value". member_realised_fdr lists every
# member's value ("S1:0.149;S2:0.142"), member_realised_fdr_mean their mean. The same for the strict edges
# (realised_fdr_strict = the highest member value of the members' STRICT calls, ...).
# A MEMBER WITH 0 CALLED EDGES (left out, and the reason is stated: 0 edges were found) is listed as "S3:0_edges_called_excluded" (CALL_ZERO_MEMBER) and left out of the max and the mean;
# call_network.R logs one MEMBER EXCLUDED line per such member (and per strict call).
# An EMPTY consensus has realised_fdr NA (as any empty network; same for the strict columns when it has no strict
# edge); the member_* columns are still filled. Non-consensus rows: every member_* and consensus_kth_* column is NA.
# max_qval: the largest fdrtool tail-area q-value among the called edges (reference only; consensus: of the k-th member
# q-values; NA in local_p consensus).
# members: NULL, or list(name = member names, fdr = each member's realised FDR, fdr_strict = the same, strict call,
# n = called edges per member, n_strict = strict called edges per member).
# called_strict: pairs x members, each member's STRICT call (global_fdr: call_strict per member; local_p: called & strict).
CALL_ZERO_MEMBER <- "0_edges_called_excluded"
call_member_fdr <- function(called, lfdr, strict, called_strict = called & strict) {
  m <- function(x) if (length(x)) mean(x) else NA_real_
  list(name = colnames(called),
       fdr = vapply(colnames(called), function(s) m(lfdr[called[, s], s]), 0, USE.NAMES = FALSE),
       fdr_strict = vapply(colnames(called), function(s) m(lfdr[called_strict[, s], s]), 0, USE.NAMES = FALSE),
       n = unname(colSums(called)), n_strict = unname(colSums(called_strict)))
}
# The members with 0 called edges (full or strict), for the log (one line each)
call_zero_members <- function(members, label, fdr) {
  for (what in c("", "strict ")) {
    n <- if (what == "") members$n else members$n_strict
    for (s in members$name[n == 0])
      cat(sprintf("MEMBER EXCLUDED [%s]: member %s called 0 %sedges (estimated network FDR <= %s): left out of the consensus realised_fdr%s (max) and member_realised_fdr%s_mean, listed as %s:%s\n",
                  label, s, what, fdr, if (what == "") "" else "_strict", if (what == "") "" else "_strict", s, CALL_ZERO_MEMBER))
  }
}
# keep_strict: the strict network (global_fdr: the strict call; local_p: keep & strict, the old strict filter).
# n_strict / n_tf_enhancer / n_enhancer_gene / realised_fdr_strict describe the STRICT NETWORK; n_strict_candidates and
# strict_candidates_mean_lfdr the strict edges of the full called set before the strict call (= the strict network in
# local_p; strict_candidates_mean_lfdr is what realised_fdr_strict meant in older versions; NA for a consensus, whose lfdr
# column is a k-th member summary).
call_summary_row <- function(keep, strict, et, lfdr, qval, n_pairs, eta0, lfdr_basis, members = NULL, keep_strict = keep & strict) {
  m <- function(x) if (length(x)) mean(x) else NA_real_
  mx <- function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
  mn <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
  lst <- function(v) paste(sprintf("%s:%s", members$name, ifelse(is.na(v), CALL_ZERO_MEMBER, sprintf("%.6g", v))), collapse = ";")
  cons <- !is.null(members)
  if (cons != (lfdr_basis == "consensus_kth_member")) stop("call_summary_row: members must be given for a consensus only")
  if (any(keep_strict & !(keep & strict))) cleo_fail("E511", "call_summary_row: the strict network must lie inside the strict edges of the called set")
  data.table(n_pairs = n_pairs, eta0 = eta0, n_called = sum(keep), n_strict = sum(keep_strict),
             n_tf_enhancer = sum(keep_strict & et == "TF-enhancer"), n_enhancer_gene = sum(keep_strict & et == "enhancer-gene"),
             n_strict_candidates = sum(keep & strict),
             lfdr_basis = lfdr_basis,
             realised_fdr = if (!cons) m(lfdr[keep]) else if (any(keep)) mx(members$fdr) else NA_real_,
             realised_fdr_strict = if (!cons) m(lfdr[keep_strict]) else if (any(keep_strict)) mx(members$fdr_strict) else NA_real_,
             strict_candidates_mean_lfdr = if (!cons) m(lfdr[keep & strict]) else NA_real_,
             member_realised_fdr = if (cons) lst(members$fdr) else NA_character_,
             member_realised_fdr_mean = if (cons) mn(members$fdr) else NA_real_,
             member_realised_fdr_strict = if (cons) lst(members$fdr_strict) else NA_character_,
             member_realised_fdr_strict_mean = if (cons) mn(members$fdr_strict) else NA_real_,
             consensus_kth_member_lfdr_mean = if (cons) m(lfdr[keep]) else NA_real_,
             consensus_kth_member_lfdr_mean_strict = if (cons) m(lfdr[keep_strict]) else NA_real_,
             max_qval = if (any(keep) && !all(is.na(qval[keep]))) max(qval[keep]) else NA_real_)
}
