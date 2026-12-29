# No-prior PERMUTATION NULL (cleo.calling.mode perm_noprior). Sourced after cleo_common.R by perm_null.R (the null fits)
# and call_network.R (the call).
#
# NULL FIT (perm_null.R): within EACH sample, every feature column is shuffled independently across the metacells
# (perm_shuffle_cols); the shuffled data are refitted with the IDENTITY target (no prior) and the SAME penalties as the
# real fit (a sample's ridge lambda_min; a fused group: the fusion fit's whole lambda matrix, ridge diagonal and fusion
# off-diagonal, nothing re-tuned). A fused group's null per-donor pcors all come from the SAME null fused fit; the null
# AVERAGE is the mean of the built members' null pcors, exactly as the real average. For every pair the saved table
# then holds the EXPECTED NULL COUNT at or above its |pcor|: E(|w_i|) = (1 / B) x #{null pairs, all B shuffles, with
# |null pcor| >= |w_i|} (perm_exceed). Only these counts are saved (not B x pairs values).
# CALL (call_network.R): ONE FDR over ALL pairs of a network (Storey & Tibshirani 2003 PNAS 100:9440; SAM, Tusher et
# al. 2001 PNAS 98:5116): FDR(t) = E(t) / R(t), R(t) = #{real pairs with |pcor| >= t}; q-value = the running minimum of
# FDR over all thresholds at or below t (perm_qvalues); called = q <= cleo.calling.network_fdr, i.e. |pcor| >= the
# lowest t with q <= network_fdr (the cutoff).
# BLOCK NULL (supplementary, internal; never changes the call): every enhancer column of a sample is moved with ONE
# shared row order (perm_shuffle_block), same no-prior rule and penalties; the FDR is computed among the
# direct-regulatory pairs only.

PERM_SEED_MOD <- 1000000L
# Seed of one null (main or block) of one network unit: seed = cleo seed (42) + offset, offset = a fixed hash of the
# key "<root>|<group>|<prior>|<unit>|<null>" (polynomial hash h = (31 h + code point) mod 2^31 - 1, exact in doubles;
# offset = h mod 1e6). The same key always gives the same seed (on any machine); the seed and the offset are written to
# null_summary.tsv and the log.
# Optional seed table (cleo.calling.seed_table): key -> offset. A key listed there takes its offset from the table
# instead of the hash, e.g. to give a sample shown under a display name the seed its original run had. Empty = the hash.
PERM_SEED_TABLE <- list()
perm_set_seed_table <- function(tab) {
  if (!is.null(tab) && length(tab)) PERM_SEED_TABLE <<- tab
  if (length(PERM_SEED_TABLE)) cat(sprintf("PARAM  seed table (cleo.calling.seed_table): %d keys\n", length(PERM_SEED_TABLE)))
}
perm_seed <- function(base, key) {
  if (!is.null(PERM_SEED_TABLE[[key]])) {
    off <- as.integer(PERM_SEED_TABLE[[key]])
    return(list(seed = as.integer(base) + off, offset = off, key = paste0(key, " (seed table)")))
  }
  h <- 0
  for (cp in utf8ToInt(key)) h <- (h * 31 + cp) %% 2147483647
  off <- as.integer(h %% PERM_SEED_MOD)
  list(seed = as.integer(base) + off, offset = off, key = key)
}

# shuffles (Y: metacells x features, centred + scaled; the shuffle keeps every column's values)
perm_shuffle_cols <- function(Y) {
  Z <- apply(Y, 2, sample)                      # every column independently (the scratch test's exact call)
  if (!is.matrix(Z)) Z <- matrix(Z, nrow = nrow(Y))
  Z
}
perm_shuffle_block <- function(Y, cols) {
  if (length(cols)) Y[, cols] <- Y[sample(nrow(Y)), cols, drop = FALSE]
  Y
}

# number of values of null_abs that are >= each value of real_abs (exact; ties count as >=)
perm_exceed <- function(real_abs, null_abs) {
  ns <- sort(null_abs, method = "radix")
  length(ns) - findInterval(real_abs, ns, left.open = TRUE)
}

# q-values of every pair from |pcor| and the expected null counts E(|w_i|).
# R(t) counts real pairs with |pcor| >= t (ties counted together); FDR = min(1, E / R); q_i = min FDR_j over every pair j
# with |w_j| <= |w_i| (a weaker threshold calls a superset). q is non-increasing in |pcor|, so {q <= fdr} = {|w| >= cutoff}.
perm_qvalues <- function(real_abs, expected) {
  if (anyNA(real_abs) || anyNA(expected)) cleo_fail("E516", "NA |pcor| or expected null count")
  n <- length(real_abs)
  if (!n) return(list(q = numeric(0), fdr = numeric(0), R = integer(0)))
  R <- perm_exceed(real_abs, real_abs)
  fdr <- pmin(1, expected / R)
  o <- order(real_abs, method = "radix")
  q <- numeric(n); q[o] <- cummin(fdr[o])
  list(q = q, fdr = fdr, R = R)
}

# The call of ONE network: keep = q <= fdr (candidates: optional logical mask applied AFTER the FDR, e.g. none).
# Returns keep, q, the cutoff (lowest |pcor| called; NA if none), n_above (= sum(keep)), expected_null (E at the cutoff)
# and estimated_fdr (E / R at the cutoff; <= fdr by construction).
perm_call <- function(w, expected, fdr) {
  a <- abs(w); qq <- perm_qvalues(a, expected)
  keep <- qq$q <= fdr
  if (!any(keep)) return(list(keep = keep, q = qq$q, cutoff = NA_real_, n_above = 0L, expected_null = NA_real_, estimated_fdr = NA_real_))
  t0 <- min(a[keep])
  if (any(a >= t0 & !keep)) cleo_fail("E516", "the permutation call is not a |pcor| threshold (internal error)")
  i0 <- which(keep & a == t0)[1]
  list(keep = keep, q = qq$q, cutoff = t0, n_above = sum(keep), expected_null = expected[i0],
       estimated_fdr = expected[i0] / qq$R[i0])
}

# ---- the calibration's safety null (cleo.calibration.safety_mode perm) ---------------------------
# The seed key of a sample's single-sample null: the SAME key as perm_null.R unit "sample" (rule cleo_perm_null_sample), so at the chosen a (whose best lambda is tune_ridge's lambda_min: same grid, folds, CV and
# target) the calibration's null IS the calling step's null of the single-sample network single_<sample>.
perm_sample_key <- function(key_root, group, prior, sample) sprintf("%s|%s|%s|sample_%s|main", key_root, group, prior, sample)
# The key the CALLED network of this sample uses: a group with >= 2 samples calls
# single_<sample> (null of cleo_perm_null_sample: key sample_<sample>); a 1-sample group calls ONLY ridge_<sample>, the
# same fit, whose null is cleo_perm_null_group's (key "group"; perm_null.R: <root>|<group>|<prior>|group|main). Returns the key and the network name.
perm_calib_key <- function(key_root, group, prior, sample, n_group_samples) {
  if (n_group_samples == 1) list(key = sprintf("%s|%s|%s|group|main", key_root, group, prior), network = paste0("ridge_", sample))
  else list(key = perm_sample_key(key_root, group, prior, sample), network = paste0("single_", sample))
}

# The no-prior permutation null of ONE sample at ridge penalty `lam`, counted for SEVERAL real networks at once.
# = perm_null.R's main null for unit "sample", step for step: set.seed(seed) once, then per shuffle b = 1..n_perm
# perm_shuffle_cols(Y) (every feature column independently across the metacells), a ridge refit with the IDENTITY target
# at `lam` (cleo_common.R fit_ridge, type "Alt"), and perm_exceed of every real |pcor| against that shuffle's null |pcor|
# of all pairs. real_abs_list: one vector of real |pcor| per network (calibration: the full-data fits of every a whose
# best lambda is `lam`; the null does not depend on a, so the n_perm refits are made ONCE per lambda). Returns the
# expected null counts E(|w_i|) per network (= null_exp of null.tsv.gz). A failed null fit stops the run (E515).
perm_null_ridge_expected <- function(Y, lam, real_abs_list, n_perm, seed, label = "") {
  I <- diag(ncol(Y)); ut <- upper.tri(I)
  cnt <- lapply(real_abs_list, function(r) numeric(length(r)))
  set.seed(seed)
  for (b in seq_len(n_perm)) {
    Pn <- fit_ridge(covML(perm_shuffle_cols(Y)), lam, I)
    if (is.null(Pn)) cleo_fail("E515", sprintf("%s: null fit %d of %d failed (identity target, lambda %g)", label, b, n_perm, lam))
    v <- abs(to_pcor(Pn)[ut])
    for (i in seq_along(cnt)) cnt[[i]] <- cnt[[i]] + perm_exceed(real_abs_list[[i]], v)
  }
  lapply(cnt, function(x) x / n_perm)
}

# The permutation edge cut of one real network for the calibration's safety rule: perm_call (ONE FDR over all pairs,
# q <= fdr) -> cutoff = the lowest called |pcor| = calling_summary.tsv cutoff_abs_pcor before the prior floor. Nothing
# called -> Inf, as the lfdr mode's "nothing kept" (then nothing, the prior included, can pass the cut).
perm_safety_cut <- function(w, expected, fdr) {
  pc <- perm_call(w, expected, fdr)
  list(edge_cut = if (is.na(pc$cutoff)) Inf else pc$cutoff, n_above = pc$n_above, expected_null = pc$expected_null,
       estimated_fdr = pc$estimated_fdr)
}

# ---- edge classes -------------------------------------------------------------------
# edge_type (6): enh-gene, enh-TF, enh-enh, TF-gene, gene-gene, TF-TF (node types Enhancer / TF / HVG = gene)
# edge_class (3): direct_regulatory (enh-gene, enh-TF) | indirect_regulatory (TF-gene, gene-gene, TF-TF) |
#                 conditional_coaccessibility (enh-enh). Labels for tables / figures: EDGE_CLASS_LABELS.
EDGE_TYPES <- c("enh-gene", "enh-TF", "enh-enh", "TF-gene", "gene-gene", "TF-TF")
EDGE_CLASSES <- c("direct_regulatory", "indirect_regulatory", "conditional_coaccessibility")
EDGE_CLASS_LABELS <- c(direct_regulatory = "direct regulatory (eGRN)", indirect_regulatory = "indirect regulatory",
                       conditional_coaccessibility = "conditional co-accessibility")
EDGE_CLASS_OF_TYPE <- c("enh-gene" = "direct_regulatory", "enh-TF" = "direct_regulatory", "enh-enh" = "conditional_coaccessibility",
                        "TF-gene" = "indirect_regulatory", "gene-gene" = "indirect_regulatory", "TF-TF" = "indirect_regulatory")
edge_type6 <- function(t1, t2) {
  ok <- c("TF", "HVG", "Enhancer")
  if (length(t1) != length(t2) || anyNA(t1) || anyNA(t2) || any(!t1 %in% ok) || any(!t2 %in% ok))
    cleo_fail("E512", "edge_type6: node types must be TF / HVG / Enhancer")
  short <- c(TF = "TF", HVG = "gene", Enhancer = "enh")
  a <- short[t1]; b <- short[t2]
  rank <- c(enh = 1L, TF = 2L, gene = 3L)       # enh first, then TF, then gene: enh-gene, enh-TF, TF-gene (one name per pair)
  swap <- rank[a] > rank[b]
  first <- ifelse(swap, b, a); second <- ifelse(swap, a, b)
  et <- paste(first, second, sep = "-")
  unname(et)
}
edge_class_of <- function(et) {
  if (any(!et %in% EDGE_TYPES)) cleo_fail("E512", sprintf("unknown edge_type: %s", paste(unique(setdiff(et, EDGE_TYPES)), collapse = ", ")))
  unname(EDGE_CLASS_OF_TYPE[et])
}

# ---- paths through a called network ------------------------------------------
# A path starts at a TF and goes TF -> enhancer -> (TF or gene); at a TF it CONTINUES (TF -> enhancer -> ...), at a
# non-TF gene it STOPS. Enhancer-enhancer edges are never used and no node is visited twice. Every prefix ending at a TF
# or a gene is a path (STAT4 - enh1 - NFKB2 is one, STAT4 - enh1 - NFKB2 - enh2 - IL1B another).
# Enumerated by length (2, 4, 6, ... edges); within a length in a fixed order (start TF, then node names). If the number
# of paths would pass max_paths, the paths of the length where it happens are kept only up to max_paths in that order
# and `capped` is TRUE (the summary says up to which length the table is complete).
# n1, n2, w, prior: the called edges; types: named node types (TF / HVG / Enhancer). Returns list(paths = data.table,
# capped, complete_to_length, n_paths).
call_paths <- function(n1, n2, w, prior, types, max_paths) {
  empty <- data.table(path = character(0), start_tf = character(0), end_node = character(0), end_type = character(0),
                      length = integer(0), signs = character(0), prior_status = character(0), supported_both_ways = logical(0))
  t1 <- unname(types[n1]); t2 <- unname(types[n2])
  key <- function(a, b) ifelse(a < b, paste(a, b, sep = "\r"), paste(b, a, sep = "\r"))
  ekey <- key(n1, n2)
  esign <- setNames(ifelse(w > 0, "+", "-"), ekey); eprior <- setNames(as.logical(prior), ekey)
  # direct-regulatory adjacency: TF -> enhancers; enhancer -> TFs and genes
  de <- xor(t1 == "Enhancer", t2 == "Enhancer")
  enh <- ifelse(t1 == "Enhancer", n1, n2)[de]; oth <- ifelse(t1 == "Enhancer", n2, n1)[de]; oty <- ifelse(t1 == "Enhancer", t2, t1)[de]
  tf2enh <- split(enh[oty == "TF"], oth[oty == "TF"])
  enh2next <- split(oth, enh)
  tf2enh <- lapply(tf2enh, function(v) sort(unique(v), method = "radix"))
  enh2next <- lapply(enh2next, function(v) sort(unique(v), method = "radix"))
  # called TF-gene / TF-TF edges (for supported_both_ways)
  tg <- (t1 == "TF" & t2 %in% c("TF", "HVG")) | (t2 == "TF" & t1 %in% c("TF", "HVG"))
  tgkeys <- ekey[tg]
  starts <- sort(names(tf2enh), method = "radix")
  out <- list(); n_out <- 0L; capped <- FALSE; complete <- 0L
  frontier <- lapply(starts, function(s) s)       # partial paths ending at a TF (start: the TF itself)
  len <- 0L
  while (length(frontier) && !capped) {
    len <- len + 2L
    level <- list(); nxt <- list()
    over <- FALSE          # stop building this level as soon as it would pass max_paths (memory stays bounded)
    for (p in frontier) {
      last <- p[length(p)]
      for (e in tf2enh[[last]]) {
        if (e %in% p) next
        for (x in enh2next[[e]]) {
          if (x %in% p) next
          q <- c(p, e, x)
          level[[length(level) + 1L]] <- q
          if (unname(types[x]) == "TF") nxt[[length(nxt) + 1L]] <- q
          if (n_out + length(level) > max_paths) { over <- TRUE; break }
        }
        if (over) break
      }
      if (over) break
    }
    if (!length(level)) break
    if (over) {
      level <- level[seq_len(max_paths - n_out)]; capped <- TRUE
    } else complete <- len
    out <- c(out, level); n_out <- n_out + length(level)
    frontier <- if (capped) list() else nxt
  }
  if (!length(out)) return(list(paths = empty, capped = FALSE, complete_to_length = complete, n_paths = 0L))
  rows <- lapply(out, function(p) {
    k <- key(p[-length(p)], p[-1])
    list(path = paste(p, collapse = "|"), start_tf = p[1], end_node = p[length(p)], end_type = unname(types[p[length(p)]]),
         length = length(p) - 1L, signs = paste(esign[k], collapse = ","), prior_status = paste(eprior[k], collapse = ","),
         supported_both_ways = key(p[1], p[length(p)]) %in% tgkeys)
  })
  list(paths = rbindlist(rows), capped = capped, complete_to_length = complete, n_paths = length(out))
}
