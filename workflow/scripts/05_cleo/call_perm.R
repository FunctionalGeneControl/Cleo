# The perm_noprior CALL of one network (sourced by call_network.R after its checks: e, ty, ftype, feats, bi, members,
# lab, net, sp, thr, damping, mode, sm, p are set there). Rules: perm_lib.R. Nothing is refitted here; the expected null
# counts come from perm_null.R's null.tsv.gz (the same pairs, in the same order, as the network's edges.tsv.gz).
# TWO calls are made for every network:
#   MAIN  : ONE FDR over ALL pairs against the full-shuffle no-prior null (null_exp_*): q_perm, called = q_perm <= thr.
#   BLOCK : the DIRECT-REGULATORY call against the block null (block_null_exp_*: every enhancer column of a sample moved
#           with one shared row order, no prior, the same penalties): the FDR among the direct pairs only (q_block).
#   Both: the prior floor on PRIOR pairs only (|pcor| <= built-in prior pcor -> removed, counted). A
#   consensus = its members' calls (fused_<s>, after their floor) with the consensus rule UNCHANGED (call_lib.R
#   call_consensus: same sign in >= k members), its q = the k-th smallest member q of its sign; then the floor on
#   |pcor_average| (prior pairs).
# mode perm_noprior: the outputs (called_edges / pagerank / paths / summary / pairs_q) are the MAIN call; block_edges.tsv.gz
#   + block_null.tsv are the block call's tables (always written when cleo.calling.block_null.enabled).
# mode perm_block (cleo.calling.block_null.downstream true; call "block<fdr>"): the outputs ARE the block call (direct
#   edges only), so every downstream step runs on it as on any call; q_perm then holds q_block (NA for non-direct pairs).
# Every pair's q is written (pairs_q.tsv.gz): no fdrtool value appears in any perm table.
source(file.path(sm@scriptdir, "perm_lib.R"))
as_block <- mode == "perm_block"
blk_on <- isTRUE(as.logical(p$block_null))
if (as_block && !blk_on) cleo_fail("E516", sprintf("%s: a perm_block call needs cleo.calling.block_null.enabled true", lab))
cat(sprintf("PERM   [%s]: %s | prior floor on prior pairs only (built-in prior pcor %.4f)\n", lab,
            if (as_block) sprintf("BLOCK-NULL direct call as the network (FDR among direct pairs <= %s)", thr) else sprintf("no-prior permutation null, one FDR over all %d pairs <= %s", nrow(e), thr), bi))
et6 <- edge_type6(ty$type_1, ty$type_2); ecl <- edge_class_of(et6)
is_prior <- as.logical(e$prior)
dmask <- ecl == "direct_regulatory"
w <- e[[sp$pcor_col]]

nl <- read_tsv_any(sm@input$null)
if (!identical(nl$node_1, e$node_1) || !identical(nl$node_2, e$node_2))
  cleo_fail("E516", sprintf("%s: null.tsv.gz does not have the edge table's pairs in the same order (%s)", lab, sm@input$null))
nsum <- fread(sm@input$null_summary, sep = "\t")
null_sfx <- function(pcor_col) sub("^pcor", "", pcor_col)                  # "" (single-sample table) or "_<s>" / "_average"
null_net <- function(pcor_col) if (pcor_col == "pcor") sp$source else sub("^pcor_", "", pcor_col)
get_null <- function(cn, mask) {
  if (!cn %in% names(nl)) cleo_fail("E516", sprintf("%s: %s lacks column %s (null not fitted for this network)", lab, sm@input$null, cn))
  v <- nl[[cn]]; if (anyNA(v[mask])) cleo_fail("E516", sprintf("%s: NA in %s", lab, cn)); v
}
seed_row <- function(netname, what) {
  r <- nsum[network == netname & null == what]
  if (nrow(r) != 1) cleo_fail("E516", sprintf("%s: null_summary.tsv has %d rows for network %s (%s null)", lab, nrow(r), netname, what))
  r
}
floor_of <- function(keep, w) keep & is_prior & abs(w) <= bi
# one network's call against one null; mask = the pairs the FDR is computed over (all, or the direct pairs)
one_call <- function(wv, ex, mask) {
  pc <- perm_call(wv[mask], ex[mask], thr)
  keep0 <- rep(FALSE, length(wv)); keep0[mask] <- pc$keep
  q <- rep(NA_real_, length(wv)); q[mask] <- pc$q
  fl <- floor_of(keep0, wv)
  list(keep = keep0 & !fl, keep0 = keep0, q = q, n_floored = sum(fl), cutoff = pc$cutoff, n_above = pc$n_above,
       expected_null = pc$expected_null, estimated_fdr = pc$estimated_fdr)
}
# q of every pair for a consensus: the k-th smallest member q among the members whose pcor has
# the sign call_consensus CHOSE (consensus_sign, where it is +1 / -1); for the other pairs (no sign with >= k called
# members) the better of the two signs. NOTE: the members' q are their permutation q-values BEFORE their prior floor, so
# a pair can show q_perm <= network_fdr and still not be called, when members' calls of it were prior pairs removed by
# their floor (|pcor| <= built-in prior pcor) or the consensus floor removed it; the `called` column says what was called.
cons_q_all <- function(Wm, Qm, k, csign) {
  kth <- function(msk) apply(ifelse(msk & !is.na(Qm), Qm, Inf), 1, function(v) { v <- sort(v); if (length(v) >= k) v[k] else Inf })
  qp <- kth(Wm > 0); qn <- kth(Wm < 0)
  q <- ifelse(csign > 0, qp, ifelse(csign < 0, qn, pmin(qp, qn))); q[!is.finite(q)] <- NA_real_; q
}
# the call of THIS network against null `what` (main | block)
run_call <- function(what) {
  pre <- if (what == "main") "null_exp" else "block_null_exp"
  mask <- if (what == "main") rep(TRUE, length(w)) else dmask
  if (sp$kind != "consensus") {
    r <- one_call(w, get_null(paste0(pre, null_sfx(sp$pcor_col)), mask), mask)
    sr <- seed_row(null_net(sp$pcor_col), what)
    r$seed <- as.character(sr$seed); r$seed_offset <- as.character(sr$seed_offset); r$n_perm <- sr$n_perm
    r$nexp <- { v <- nl[[paste0(pre, null_sfx(sp$pcor_col))]]; v[!mask] <- NA_real_; v }
    r$cons <- NULL; r$mem <- NULL; r$q_all <- r$q
    cat(sprintf("CALL   [%s, %s null]: cutoff |pcor| >= %s | %d pairs above | expected null %s | estimated FDR %s | prior floor removed %d -> %d called\n",
                lab, what, if (is.na(r$cutoff)) "NA (none)" else sprintf("%.4f", r$cutoff), r$n_above,
                if (is.na(r$expected_null)) "NA" else sprintf("%.1f", r$expected_null),
                if (is.na(r$estimated_fdr)) "NA" else sprintf("%.4f", r$estimated_fdr), r$n_floored, sum(r$keep)))
    return(r)
  }
  ck <- consensus_k(p$consensus_min_samples, length(members), sm@wildcards$group); k <- ck$k
  Wm <- sapply(members, function(s) e[[paste0("pcor_", s)]]); if (!is.matrix(Wm)) Wm <- matrix(Wm, ncol = length(members), dimnames = list(NULL, members))
  Cm <- matrix(FALSE, nrow(Wm), ncol(Wm), dimnames = dimnames(Wm)); Qm <- Cm * NA_real_
  mf <- setNames(numeric(length(members)), members); mn <- setNames(integer(length(members)), members); mfl <- mn
  for (s in members) {
    rs <- one_call(Wm[, s], get_null(paste0(pre, "_", s), mask), mask)
    Cm[, s] <- rs$keep; Qm[, s] <- rs$q; mf[[s]] <- rs$estimated_fdr; mn[[s]] <- sum(rs$keep); mfl[[s]] <- rs$n_floored
    cat(sprintf("MEMBER [%s, %s null, member %s]: cutoff %s | estimated FDR %s | prior floor removed %d -> %d called (= the called network fused_%s)\n",
                lab, what, s, if (is.na(rs$cutoff)) "NA" else sprintf("%.4f", rs$cutoff), if (is.na(rs$estimated_fdr)) "NA" else sprintf("%.4f", rs$estimated_fdr),
                rs$n_floored, sum(rs$keep), s))
  }
  cons <- call_consensus(Cm, Wm, Qm, Qm, k)           # the consensus rule, unchanged; lfdr / qval slots = the members' q
  fl <- floor_of(cons$in_consensus, w)
  sr <- nsum[network %in% members & null == what]
  r <- list(keep = cons$in_consensus & !fl, keep0 = cons$in_consensus, q = cons$lfdr, n_floored = sum(fl), cutoff = NA_real_,
            n_above = sum(cons$in_consensus), expected_null = NA_real_, estimated_fdr = NA_real_, cons = cons, k = k,
            mem = list(name = members, fdr = unname(mf), n = unname(mn), n_floored = unname(mfl)),
            seed = paste(unique(sr$seed), collapse = ";"), seed_offset = paste(unique(sr$seed_offset), collapse = ";"),
            n_perm = unique(sr$n_perm)[1], nexp = rep(NA_real_, length(w)), q_all = cons_q_all(Wm, Qm, k, cons$consensus_sign))
  r$q_all[!mask] <- NA_real_
  for (s in members[mn == 0])
    cat(sprintf("MEMBER EXCLUDED [%s, %s null]: member %s called 0 edges: left out of realised_fdr (max) and member_realised_fdr_mean, listed as %s:%s\n",
                lab, what, s, s, CALL_ZERO_MEMBER))
  cat(sprintf("CONSENSUS [%s, %s null]: same sign in >= %d of %d member calls: %d; prior floor removed %d -> %d; sign conflicts %d\n",
              lab, what, k, length(members), sum(cons$in_consensus), r$n_floored, sum(r$keep), sum(cons$sign_conflict)))
  r
}
fdr_of <- function(r) if (is.null(r$mem)) r$estimated_fdr else { ok <- r$mem$n > 0; if (any(r$keep) && any(ok)) max(r$mem$fdr[ok]) else NA_real_ }

M <- run_call("main")
B <- if (blk_on) run_call("block") else NULL
R <- if (as_block) B else M                        # the call this job writes as THE network
for (x in list(M, B)) if (!is.null(x) && any(x$keep & is_prior & abs(w) <= bi))
  cleo_fail("E511", sprintf("%s: a called prior pair has |pcor| <= the built-in prior pcor after the floor", lab))
if (R$n_floored > 0) cleo_warn("W511", sprintf("%s: %d called PRIOR pair(s) weaker than the prior's own pcor (%.4f) removed (prior floor)", lab, R$n_floored, bi))
cat(sprintf("PRIOR FLOOR [%s]: removed %d called prior pair(s) with |pcor| <= built-in prior pcor %.4f (non-prior pairs are never floored)\n", lab, R$n_floored, bi))
if (!any(R$keep))
  cleo_warn("W512", sprintf("%s: no edge is called at a permutation FDR <= %s%s; an EMPTY network is written", lab, thr,
                            if (sp$kind == "consensus") sprintf(" in >= %d member(s) with the same sign", R$k) else ""))

# ---- called edges (the call R) ---------------------------------------------------------------------------------------
base <- data.table(network = net, node_1 = e$node_1, node_2 = e$node_2, type_1 = ty$type_1, type_2 = ty$type_2,
                   edge_type = et6, edge_class = ecl, prior = is_prior, pcor = w)
out <- copy(base)[, `:=`(q_perm = R$q, null_exp = R$nexp)]
if (!is.null(R$cons)) out[, `:=`(consensus_sign = R$cons$consensus_sign, n_samples_called = R$cons$n_samples_called,
                                 n_samples_called_opposite = R$cons$n_samples_called_opposite, sign_conflict = R$cons$sign_conflict, k = R$k)]
if (!is.null(R$cons))
  cat(sprintf("CONSENSUS SIGN [%s]: %d of %d called edge(s) have sign(pcor_average) != consensus_sign (downstream readers use consensus_sign)\n",
              lab, sum(R$keep & sign(w) != R$cons$consensus_sign), sum(R$keep)))
kept <- out[R$keep][order(-abs(pcor), node_1, node_2, method = "radix")]
why_empty <- if (R$n_floored > 0 && R$n_above == R$n_floored)
  sprintf("all %d edges called at a permutation FDR <= %s were prior pairs removed by the prior floor, CLEO-W511 / CLEO-W512", R$n_floored, thr) else
  sprintf("no edge called at a permutation FDR <= %s (%s)%s, CLEO-W512", thr, if (as_block) "block null, direct pairs" else "no-prior null",
          if (sp$kind == "consensus") sprintf(" with the same sign in >= %d member(s)", R$k) else "")
cleo_write_table(kept, sm@output$edges, why_empty, sep = "\t")

# ---- every pair's q: pairs_q.tsv.gz ---------------------------------------------------------------------------
pq <- copy(base)[, `:=`(q_perm = R$q_all, called = R$keep)]
fwrite(pq, sm@output$pairs_q, sep = "\t")

# ---- PageRank on the WHOLE called network (every node, enhancers too) -----------------------------------------------
pr <- call_pagerank(kept$node_1, kept$node_2, kept$pcor, feats, unname(ftype[feats]), damping)
pr <- cbind(data.table(network = net), pr)[order(-pagerank, node, method = "radix")]
fwrite(pr, sm@output$pagerank, sep = "\t")

# ---- paths (TF -> enhancer -> TF / gene) ----------------------------------------------------------------------------
# the edge sign of a consensus is consensus_sign (the members' agreed sign), never sign(pcor_average)
pa <- call_paths(kept$node_1, kept$node_2, if (!is.null(R$cons)) abs(kept$pcor) * kept$consensus_sign else kept$pcor, kept$prior,
                 ftype, as.integer(p$max_paths))
if (pa$capped) cleo_warn("W513", sprintf("%s: more than %d paths; the table is complete up to length %d and cut at %d paths (cleo.calling.max_paths)",
                                         lab, as.integer(p$max_paths), pa$complete_to_length, pa$n_paths))
cat(sprintf("PATHS  [%s]: %d paths (TF -> enhancer -> TF / gene)%s; supported both ways %d\n", lab, pa$n_paths,
            if (pa$capped) sprintf(", CAPPED at cleo.calling.max_paths = %d (complete up to length %d)", as.integer(p$max_paths), pa$complete_to_length) else "",
            sum(pa$paths$supported_both_ways)))
cleo_write_table(cbind(data.table(network = rep(net, nrow(pa$paths))), pa$paths), sm@output$paths,
                 "no path TF -> enhancer -> TF / gene in the called network", sep = "\t")

# ---- block-null tables: the direct call vs the block null, and its overlap with the main call -----------------------
if (blk_on) {
  inb <- B$keep; inm <- M$keep & dmask
  be <- copy(base)[, `:=`(q_block = B$q_all, q_perm = M$q_all, block_called = inb, main_called = inm,
                         overlap = ifelse(inb & inm, "both", ifelse(inb, "block_only", ifelse(inm, "main_only", NA_character_))))]
  if (!is.null(B$cons)) be[, consensus_sign_block := ifelse(inb, B$cons$consensus_sign, NA_integer_)]
  be <- be[inb | inm][order(-abs(pcor), node_1, node_2, method = "radix")]
  cleo_write_table(be, sm@output$block_edges, sprintf("no direct edge called by the block null or by the main call at FDR <= %s", thr), sep = "\t")
  bt <- data.table(network = net, null = "block (all enhancer columns of a sample shuffled with one shared row order; no prior; same penalties)",
                   n_perm = B$n_perm, seed = B$seed, seed_offset = B$seed_offset, n_direct_pairs = sum(dmask),
                   cutoff_abs_pcor = B$cutoff, n_above_cutoff = B$n_above, expected_null = B$expected_null, estimated_fdr = fdr_of(B),
                   n_floored = B$n_floored, n_called = sum(inb), n_enh_gene = sum(inb & et6 == "enh-gene"), n_enh_TF = sum(inb & et6 == "enh-TF"),
                   n_prior_called = sum(inb & is_prior), n_main_direct = sum(inm), n_both = sum(inb & inm), n_block_only = sum(inb & !inm),
                   n_main_only = sum(inm & !inb),
                   member_realised_fdr = if (is.null(B$mem)) NA_character_ else paste(sprintf("%s:%s", B$mem$name, ifelse(B$mem$n == 0, CALL_ZERO_MEMBER, sprintf("%.6g", B$mem$fdr))), collapse = ";"))
  cat(sprintf("BLOCK  [%s]: direct pairs %d | cutoff %s | %d direct edges (expected false %s, FDR %s) | main call's direct edges %d: both %d, block only %d, main only %d\n",
              lab, sum(dmask), if (is.na(B$cutoff)) "NA" else sprintf("%.4f", B$cutoff), sum(inb),
              if (is.na(B$expected_null)) "NA" else sprintf("%.1f", B$expected_null), if (is.na(bt$estimated_fdr)) "NA" else sprintf("%.4f", bt$estimated_fdr),
              sum(inm), bt$n_both, bt$n_block_only, bt$n_main_only))
} else {
  cleo_write_table(copy(base)[0][, `:=`(q_block = numeric(0), q_perm = numeric(0), block_called = logical(0), main_called = logical(0), overlap = character(0))],
                   sm@output$block_edges, "block null not run (cleo.calling.block_null.enabled false)", sep = "\t")
  bt <- data.table(network = net, null = "not run (cleo.calling.block_null.enabled false)", n_direct_pairs = sum(dmask), n_main_direct = sum(M$keep & dmask))
}
fwrite(bt, sm@output$block, sep = "\t")

# ---- summary row (the call R) -------------------------------------------------------------------------------------
lst <- function(m) paste(sprintf("%s:%s", m$name, ifelse(m$n == 0, CALL_ZERO_MEMBER, sprintf("%.6g", m$fdr))), collapse = ";")
summ <- data.table(group = sm@wildcards$group, prior = sm@wildcards$prior, call = sm@wildcards$call, mode = mode, threshold = thr,
                   network = net, kind = sp$kind, n_samples = max(1L, length(members)), k = if (is.null(R$k)) NA_integer_ else R$k, n_pairs = nrow(e),
                   fdr_pairs = if (as_block) "direct_regulatory" else "all", n_perm = R$n_perm, seed = R$seed, seed_offset = R$seed_offset,
                   cutoff_abs_pcor = R$cutoff, n_above_cutoff = R$n_above, expected_null = R$expected_null,
                   estimated_fdr = R$estimated_fdr, n_floored = R$n_floored, n_called = sum(R$keep),
                   realised_fdr = fdr_of(R),
                   member_realised_fdr = if (is.null(R$mem)) NA_character_ else lst(R$mem),
                   member_realised_fdr_mean = if (is.null(R$mem) || !any(R$mem$n > 0)) NA_real_ else mean(R$mem$fdr[R$mem$n > 0]),
                   member_n_floored = if (is.null(R$mem)) NA_character_ else paste(sprintf("%s:%d", R$mem$name, R$mem$n_floored), collapse = ";"))
for (cl in EDGE_CLASSES) summ[[paste0("n_", cl)]] <- sum(R$keep & ecl == cl)
for (t in EDGE_TYPES) summ[[paste0("n_", gsub("-", "_", t))]] <- sum(R$keep & et6 == t)
nprior <- sum(R$keep & is_prior); ndp <- sum(R$keep & dmask & is_prior); nd <- sum(R$keep & dmask)
summ[, `:=`(n_prior_called = nprior, n_direct_prior = ndp, share_prior_in_direct = if (nd) ndp / nd else NA_real_,
            min_abs_pcor = if (any(R$keep)) min(abs(w[R$keep])) else NA_real_, builtin_prior_pcor = bi,
            n_paths = pa$n_paths, paths_capped = pa$capped, paths_complete_to_length = pa$complete_to_length,
            block_n_called = if (blk_on) sum(B$keep) else NA_integer_, block_cutoff_abs_pcor = if (blk_on) B$cutoff else NA_real_,
            block_n_both_with_main = if (blk_on) sum(B$keep & M$keep & dmask) else NA_integer_)]
if (!is.na(summ$realised_fdr) && summ$realised_fdr > thr + CALL_REALISED_TOL)
  cleo_fail("E511", sprintf("%s: estimated FDR %.4f exceeds network_fdr %s", lab, summ$realised_fdr, thr))
print(summ, digits = 4)
fwrite(summ, sm@output$summary, sep = "\t")
cleo_log_count(sprintf("%s: called edges (direct regulatory)", lab), n = sprintf("%d (%d)", sum(R$keep), sum(R$keep & dmask)))
cleo_log_done(sm)
quit(save = "no", status = 0)
